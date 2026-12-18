#!/usr/bin/env python3
"""5.537 (STMACH): transient station fluid machinery (pump / compressor)
on the lumped transient network (chflow-1d-transient).

usage: check_transient_station_mach.py <solver> <case.dict>

A top-level `stationMach { <name> { pipe <pipe>; kind pump|compressor;
units <n>; [series true;] shutoffHead/headAtRate | shutoffRise/riseAtRate;
rate <m3/s>; speed0; speedCmd; speedCmdTime; speedTau; running <n> |
runTime (..); runUnits (..); checkValve true; [surgeFlow; recycleGain;
recycleMax;] } }` block puts one machine on a pipe (one wellbore element
per pipe). The machine charges its pressure rise along the flow direction
in the pipe momentum row:
    pump parallel: rise = rho g max(0, N^2 H0 - (H0 - Hq) (q/u)^2 / Qr^2)
    pump series:   rise = rho g u max(0, N^2 H0 - (H0 - Hq) q^2 / Qr^2)
    compressor:    rise = max(0, N^2 R0 - (R0 - R1) (q + qr)^2/(u^2 Qr^2))
with the speed schedule the closed-form first-order lag (or the instant
step when speedTau <= 0), u the effective running units (`running` or the
piecewise-linear runTime/runUnits table, fractional during a ramp), and the
compressor antisurge recycle qr latched at step entry from the committed
rate:
    qr = clamp(recycleGain (surgeFlow - q_prev), 0, recycleMax)
A check valve seals the pipe (Q = 0, no rise charged) for the step when the
shutoff drive dp - rho g elevation + rise(q = 0) <= 0, latched from the
committed state.

The checker replays the whole march from the printed 17-digit `stationMach`
rows and the 12-digit node/pipe/branchOut rows: the speed lag, the units
table, the curve rise against the committed rate, the recycle law, the
surge flag, the check-valve seal latch, the pipe momentum row (with the
machine rise charged) and the free-node pressure row. Arms: the declared
chain, a series-pump variant, a runTime/runUnits ramped variant (fractional
units and a seal/reopen cycle), a recycle-clamped variant, a surge-off
variant, a sealed-pump variant, the undeclared twin and every loud refusal.
"""
import math
import os
import re
import subprocess
import sys
import tempfile

if len(sys.argv) != 3:
    raise SystemExit(__doc__)
SOLVER, CASE = sys.argv[1:3]
BASE = open(CASE).read()
FAILS = []


def ok(name, cond, detail=""):
    print(("ok:   " if cond else "FAIL: ") + name
          + (f" ({detail})" if detail else ""))
    if not cond:
        FAILS.append(name)


def run_text(text, timeout=180):
    fd, path = tempfile.mkstemp(suffix=".dict")
    with os.fdopen(fd, "w") as fh:
        fh.write(text)
    try:
        r = subprocess.run([SOLVER, path], capture_output=True, text=True,
                           timeout=timeout)
        return r.returncode, r.stdout + r.stderr
    finally:
        os.unlink(path)


# ---- declared constants (the case text is the source of these) -------------
DT = 0.001
RHO = 850.0
G = 9.80665
RG = RHO * G
PIPES = {"P1": ("A", "B", 2.0, 0.1), "P2": ("B", "C", 2.0, 0.1)}
INERTIA = {nm: RHO * L / (0.25 * math.pi * d * d)
           for nm, (_, _, L, d) in PIPES.items()}
VOL = {"B": 2.0}
BULK = {"B": 2.0e8}
PUMP = dict(name="PUMP", pipe="P1", kind="pump", units=2.0, series=False,
            r0=20.0, r1=8.0, rate=0.02, speed0=1.0, speedCmd=1.2,
            tCmd=0.3, tau=0.1, check=True, runT=None, runU=None,
            surgeFlow=0.0, recycleGain=1.0, recycleMax=0.0)
COMP = dict(name="COMP", pipe="P2", kind="compressor", units=2.0,
            series=False, r0=2.0e5, r1=0.8e5, rate=0.05, speed0=1.0,
            speedCmd=1.1, tCmd=0.5, tau=0.12, check=True, runT=None,
            runU=None, surgeFlow=0.02, recycleGain=1.0, recycleMax=0.03)


def parse(out):
    frames = []
    cur = None
    for line in out.splitlines():
        body = line.replace("[chflow] ", "").strip()
        tok = body.split()
        if not tok:
            continue
        if tok[0] == "t" and len(tok) == 2:
            try:
                cur = {"t": float(tok[1]), "nodes": {}, "pipes": {},
                       "mach": {}, "branch": {}}
                frames.append(cur)
            except ValueError:
                pass
        elif cur is None:
            continue
        elif tok[0] == "node":
            cur["nodes"][tok[1]] = (float(tok[tok.index("p") + 1]),
                                    float(tok[tok.index("alpha") + 1]))
        elif tok[0] == "pipe":
            cur["pipes"][tok[1]] = float(tok[tok.index("Q") + 1])
        elif tok[0] == "stationMach":
            cur["mach"][tok[1]] = {
                "pipe": tok[3], "kind": tok[5],
                "units": float(tok[tok.index("units") + 1]),
                "speed": float(tok[tok.index("speed") + 1]),
                "rise": float(tok[tok.index("rise") + 1]),
                "recycle": float(tok[tok.index("recycle") + 1]),
                "surge": int(tok[tok.index("surge") + 1]),
                "sealed": int(tok[tok.index("sealed") + 1])}
        elif tok[0] == "branchOut":
            cur["branch"][tok[1]] = {
                "dpbr": float(tok[tok.index("dpbr") + 1]),
                "dpfbr": float(tok[tok.index("dpfbr") + 1]),
                "dpgbr": float(tok[tok.index("dpgbr") + 1]),
                "dpabr": float(tok[tok.index("dpabr") + 1])}
    return frames


def speed_at(m, t):
    if t < m["tCmd"]:
        return m["speed0"]
    if not (m["tau"] > 0):
        return m["speedCmd"]
    return m["speedCmd"] + (m["speed0"] - m["speedCmd"]) * \
        math.exp(-(t - m["tCmd"]) / m["tau"])


def table_at(ts, vs, t):
    if t < ts[0]:
        return vs[0]
    if t >= ts[-1]:
        return vs[-1]
    lo = hi = 0
    for i in range(1, len(ts)):
        if t < ts[i]:
            lo, hi = i - 1, i
            break
    span = ts[hi] - ts[lo]
    if span <= 0:
        return vs[hi]
    return vs[lo] + (t - ts[lo]) / span * (vs[hi] - vs[lo])


def units_at(m, t):
    if m["runT"] is None:
        return m["units"] if m.get("running") is None else m["running"]
    return table_at(m["runT"], m["runU"], t)


def recycle_of(m, q_prev):
    if m["kind"] != "compressor" or not (m["surgeFlow"] > 0):
        return 0.0
    hi = m["recycleMax"] if m["recycleMax"] > 0 else 0.0
    return min(max(m["recycleGain"] * (m["surgeFlow"] - q_prev), 0.0), hi)


def rise_raw(m, q, u, n, recycle):
    """The curve value in the curve's own unit (pump m; compressor Pa)."""
    if not (u > 0):
        return 0.0
    if m["kind"] == "pump":
        if m["series"]:
            h = u * (n * n * m["r0"] - (m["r0"] - m["r1"]) * q * q
                     / (m["rate"] * m["rate"]))
        else:
            q1 = q / u
            h = n * n * m["r0"] - (m["r0"] - m["r1"]) * q1 * q1 \
                / (m["rate"] * m["rate"])
        return max(h, 0.0)
    qc = q + recycle
    r = n * n * m["r0"] - (m["r0"] - m["r1"]) * qc * qc \
        / (u * u * m["rate"] * m["rate"])
    return max(r, 0.0)


def rise_pa(m, q, u, n, recycle):
    v = rise_raw(m, q, u, n, recycle)
    return RG * v if m["kind"] == "pump" else v


def sealed_expected(m, pF_prev, pTo_prev, u, n, recycle):
    if not m["check"]:
        return False
    r0 = rise_pa(m, 0.0, u, n, recycle)
    return pF_prev - pTo_prev + r0 <= 0.0


def replay(frames, machs, tag):
    worst = {"units": 0.0, "speed": 0.0, "recycle": 0.0, "rise": 0.0,
             "flag": 0.0, "mom": 0.0, "row": 0.0, "qseal": 0.0}
    seen = {"speed_mid": 0, "surge_on": 0, "surge_off": 0, "clamp": 0,
            "frac": 0, "sealed": {}, "reopened": {}, "sealed_frame": {}}
    for m in machs:
        seen["sealed"][m["name"]] = 0
        seen["reopened"][m["name"]] = 0
        seen["sealed_frame"][m["name"]] = []
    for n in range(len(frames)):
        f = frames[n]
        f0 = frames[n - 1] if n > 0 else None
        for m in machs:
            nm = m["name"]
            sm = f["mach"].get(nm)
            if sm is None:
                worst["flag"] = 1e30
                continue
            pipe = m["pipe"]
            frm, to = PIPES[pipe][0], PIPES[pipe][1]
            q = f["pipes"][pipe]
            q_prev = f0["pipes"][pipe] if f0 else 0.0
            # step-entry state: the committed frame for n >= 1, the initial
            # state for the t = 0 readout
            pF_prev = f0["nodes"][frm][0] if f0 else f["nodes"][frm][0]
            pTo_prev = f0["nodes"][to][0] if f0 else f["nodes"][to][0]
            u = units_at(m, f["t"])
            nrm = speed_at(m, f["t"])
            recl = recycle_of(m, q_prev)
            seal = sealed_expected(m, pF_prev, pTo_prev, u, nrm, recl)
            if seal:
                worst["qseal"] = max(worst["qseal"], abs(q))
                rise = 0.0
            else:
                rise = rise_pa(m, q, u, nrm, recl)
            surge = m["kind"] == "compressor" and m["surgeFlow"] > 0 \
                and q < m["surgeFlow"]
            if sm["kind"] != m["kind"] or sm["pipe"] != pipe:
                worst["flag"] = 1e30
            worst["units"] = max(worst["units"], abs(sm["units"] - u))
            worst["speed"] = max(worst["speed"], abs(sm["speed"] - nrm))
            worst["recycle"] = max(worst["recycle"],
                                   abs(sm["recycle"] - recl))
            worst["rise"] = max(worst["rise"], abs(sm["rise"] - rise))
            if sm["surge"] != (1 if surge else 0) \
                    or sm["sealed"] != (1 if seal else 0):
                worst["flag"] = max(worst["flag"], 1.0)
            # witnesses
            lo, hi = min(m["speed0"], m["speedCmd"]), \
                max(m["speed0"], m["speedCmd"])
            if lo + 1e-9 < nrm < hi - 1e-9:
                seen["speed_mid"] += 1
            if surge:
                seen["surge_on"] += 1
            else:
                seen["surge_off"] += 1
            if m["kind"] == "compressor" and m["surgeFlow"] > 0 \
                    and m["recycleMax"] > 0 \
                    and m["recycleGain"] * (m["surgeFlow"] - q_prev) \
                    > m["recycleMax"] + 1e-12:
                seen["clamp"] += 1
            if m["runT"] is not None and 1e-9 < u < m["units"] - 1e-9:
                seen["frac"] += 1
            if n == 0:
                continue
            if seal:
                seen["sealed"][nm] += 1
                seen["sealed_frame"][nm].append(n)
            elif seen["sealed"][nm] > 0:
                seen["reopened"][nm] += 1
            # pipe momentum row, only when the pipe answered with its law
            if not seal:
                b = f["branch"][pipe]
                dq = (q - q_prev) / DT * INERTIA[pipe]
                rhs = b["dpbr"] - b["dpgbr"] - b["dpfbr"] - b["dpabr"] + rise
                worst["mom"] = max(worst["mom"], abs(dq - rhs))
        # free-node pressure rows
        if f0 is not None:
            for nd, vol in VOL.items():
                stor = vol / (BULK[nd] * DT) * (
                    f["nodes"][nd][0] - f0["nodes"][nd][0])
                sumin = 0.0
                for pname, (frm, to, _, _) in PIPES.items():
                    if to == nd:
                        sumin += f["pipes"][pname]
                    if frm == nd:
                        sumin -= f["pipes"][pname]
                worst["row"] = max(worst["row"], abs(stor - sumin))
    return worst, seen


def check_case(out, machs, tag):
    frames = parse(out)
    ok(f"{tag}: {len(frames)} frames parsed", len(frames) > 1,
       f"{len(frames)}")
    per = [len(f["mach"]) for f in frames]
    ok(f"{tag}: one stationMach row per machine per frame",
       all(c == len(machs) for c in per), f"min {min(per)} max {max(per)}")
    ok(f"{tag}: frame clock is n*dt",
       all(abs(f["t"] - n * DT) < 1e-12 for n, f in enumerate(frames)))
    worst, seen = replay(frames, machs, tag)
    ok(f"{tag}: running units schedule replayed", worst["units"] < 1e-10,
       f"max {worst['units']:.3e}")
    ok(f"{tag}: speed lag replayed (closed form)", worst["speed"] < 1e-10,
       f"max {worst['speed']:.3e}")
    ok(f"{tag}: antisurge recycle law replayed", worst["recycle"] < 1e-12,
       f"max {worst['recycle']:.3e}")
    ok(f"{tag}: curve rise (and the sealed zero) replayed",
       worst["rise"] < 1e-4, f"max {worst['rise']:.3e} Pa")
    ok(f"{tag}: surge / sealed flags replayed", worst["flag"] == 0.0,
       f"worst {worst['flag']}")
    ok(f"{tag}: sealed check valve forces Q = 0", worst["qseal"] < 1e-15,
       f"max {worst['qseal']:.3e}")
    ok(f"{tag}: pipe momentum rows carry dp - grav - friction - valve + rise",
       worst["mom"] < 1e-2, f"max {worst['mom']:.3e} Pa")
    ok(f"{tag}: free-node pressure rows close", worst["row"] < 1e-6,
       f"max {worst['row']:.3e}")
    return frames, seen


def drop_block(text, keyword):
    m = re.search(r"\n" + keyword + r"\s*\{", text)
    if not m:
        raise SystemExit(f"drop_block: no {keyword}")
    i = text.index("{", m.start())
    depth = 0
    j = i
    while j < len(text):
        if text[j] == "{":
            depth += 1
        elif text[j] == "}":
            depth -= 1
            if depth == 0:
                break
        j += 1
    return text[:m.start()] + text[j + 1:]


# =========================== main declared case ============================
rc, out = run_text(BASE)
ok("declared case ran", rc == 0, f"rc={rc}")
frames, seen = check_case(out, [PUMP, COMP], "main")
end = frames[-1]
ok("main: pump and compressor both run (positive rates both sides)",
   end["pipes"]["P1"] > 0.005 and end["pipes"]["P2"] > 0.005,
   f"q {end['pipes']['P1']:.4g} {end['pipes']['P2']:.4g}")
ok("main: both rises are on the live (positive) curve",
   end["mach"]["PUMP"]["rise"] > 1e5 and end["mach"]["COMP"]["rise"] > 1e5)
ok("main: pump speed lags up through its command (1 -> 1.2 at 0.3 s)",
   seen["speed_mid"] > 0
   and abs(frames[0]["mach"]["PUMP"]["speed"] - 1.0) < 1e-12
   and 1.19 < end["mach"]["PUMP"]["speed"] < 1.2,
   f"N_end {end['mach']['PUMP']['speed']:.6f}")
ok("main: compressor speed lags up through its command (1 -> 1.1 at 0.5 s)",
   abs(frames[0]["mach"]["COMP"]["speed"] - 1.0) < 1e-12
   and 1.09 < end["mach"]["COMP"]["speed"] < 1.1,
   f"N_end {end['mach']['COMP']['speed']:.6f}")
ok("main: compressor surges early and its recycle pays out downstream",
   frames[0]["mach"]["COMP"]["surge"] == 1
   and frames[0]["mach"]["COMP"]["recycle"] > 0.015
   and end["mach"]["COMP"]["recycle"] < frames[0]["mach"]["COMP"]["recycle"],
   f"qr0 {frames[0]['mach']['COMP']['recycle']:.4g} "
   f"qr_end {end['mach']['COMP']['recycle']:.4g}")
ok("main: the pump never surges and its recycle stays zero",
   all(f["mach"]["PUMP"]["surge"] == 0
       and f["mach"]["PUMP"]["recycle"] == 0.0 for f in frames))
ok("main: both check valves stay open throughout (drive > 0)",
   seen["sealed"]["PUMP"] == 0 and seen["sealed"]["COMP"] == 0)
ok("main: the vessel pressure settles between the two anchors",
   1.0e5 < end["nodes"]["B"][0] < 4.0e5,
   f"p_B {end['nodes']['B'][0]:.6g}")

# =========================== series pump arm ==============================
ser = BASE.replace("        kind pump;\n        units 2;\n"
                   "        shutoffHead 20;",
                   "        kind pump;\n        units 2;\n"
                   "        series true;\n        shutoffHead 20;")
ok("series variant built", ser != BASE)
rc, out = run_text(ser)
ok("series arm ran", rc == 0, f"rc={rc}")
pump_s = dict(PUMP)
pump_s["series"] = True
frames_s, seen_s = check_case(out, [pump_s, COMP], "series")
ok("series arm: series rise is u times the unit head (different trajectory)",
   abs(frames_s[-1]["mach"]["PUMP"]["rise"]
       - frames[-1]["mach"]["PUMP"]["rise"]) > 1e4
   and frames_s[-1]["pipes"]["P1"] > 0.01,
   f"rise {frames_s[-1]['mach']['PUMP']['rise']:.6g} vs "
   f"{frames[-1]['mach']['PUMP']['rise']:.6g}")

# =========================== runTime/runUnits arm =========================
tab = BASE.replace("        kind pump;\n        units 2;\n"
                   "        shutoffHead 20;",
                   "        kind pump;\n        units 2;\n"
                   "        series true;\n        shutoffHead 20;")
tab = tab.replace("        speedTau 0.1;\n        running 2;\n"
                  "        checkValve true;",
                  "        speedTau 0.1;\n"
                  "        runTime (0 0.3105 0.4235 0.8675);\n"
                  "        runUnits (2 0 0 2);\n"
                  "        checkValve true;")
ok("run table variant built", tab != BASE)
rc, out = run_text(tab)
ok("run table arm ran", rc == 0, f"rc={rc}")
pump_t = dict(PUMP)
pump_t["series"] = True
pump_t["runT"] = [0.0, 0.3105, 0.4235, 0.8675]
pump_t["runU"] = [2.0, 0.0, 0.0, 2.0]
pump_t["running"] = None
frames_t, seen_t = check_case(out, [pump_t, COMP], "table")
ok("table arm: fractional running units occur on the ramp",
   seen_t["frac"] > 0, f"frac {seen_t['frac']}")
ok("table arm: the pump check valve seals while every unit is down and "
   "reopens when they return",
   seen_t["sealed"]["PUMP"] > 0 and seen_t["reopened"]["PUMP"] > 0,
   f"sealed {seen_t['sealed']['PUMP']} reopened "
   f"{seen_t['reopened']['PUMP']}")
ok("table arm: the pump returns to full rise once all units are back",
   abs(frames_t[-1]["mach"]["PUMP"]["units"] - 2.0) < 1e-12
   and frames_t[-1]["mach"]["PUMP"]["rise"] > 1e5)

# =========================== recycle-clamp arm =============================
clmp = BASE.replace("        surgeFlow 0.02;\n        recycleGain 1.0;\n"
                    "        recycleMax 0.03;",
                    "        surgeFlow 0.05;\n        recycleGain 3.0;\n"
                    "        recycleMax 0.01;")
ok("recycle-clamp variant built", clmp != BASE)
rc, out = run_text(clmp)
ok("recycle-clamp arm ran", rc == 0, f"rc={rc}")
comp_c = dict(COMP)
comp_c.update(surgeFlow=0.05, recycleGain=3.0, recycleMax=0.01)
frames_c, seen_c = check_case(out, [PUMP, comp_c], "clamp")
ok("clamp arm: recycle sits on the ceiling while the surge gap is wide",
   seen_c["clamp"] > 0
   and all(abs(f["mach"]["COMP"]["recycle"] - 0.01) < 1e-15
           or f["mach"]["COMP"]["recycle"] < 0.01 for f in frames_c),
   f"clamp frames {seen_c['clamp']}")

# =========================== surge-off arm =================================
soff = BASE.replace("        surgeFlow 0.02;\n", "        surgeFlow 0.005;\n")
ok("surge-off variant built", soff != BASE)
rc, out = run_text(soff)
ok("surge-off arm ran", rc == 0, f"rc={rc}")
comp_s = dict(COMP)
comp_s["surgeFlow"] = 0.005
frames_o, seen_o = check_case(out, [PUMP, comp_s], "surgeoff")
ok("surge-off arm: surge trips early then clears once flow exceeds the line",
   seen_o["surge_on"] > 0 and seen_o["surge_off"] > 0
   and frames_o[-1]["mach"]["COMP"]["surge"] == 0
   and frames_o[-1]["mach"]["COMP"]["recycle"] == 0.0,
   f"on {seen_o['surge_on']} off {seen_o['surge_off']}")

# =========================== sealed-pump arm ===============================
seal = BASE.replace("        shutoffHead 20;\n        headAtRate 8;",
                    "        shutoffHead 3;\n        headAtRate 1;")
ok("sealed-pump variant built", seal != BASE)
rc, out = run_text(seal)
ok("sealed-pump arm ran", rc == 0, f"rc={rc}")
pump_p = dict(PUMP)
pump_p.update(r0=3.0, r1=1.0)
frames_p, seen_p = check_case(out, [pump_p, COMP], "sealpump")
ok("seal arm: the pump check valve holds Q = 0 on every step",
   seen_p["sealed"]["PUMP"] == len(frames_p) - 1
   and all(abs(f["pipes"]["P1"]) < 1e-15 for f in frames_p)
   and all(f["mach"]["PUMP"]["rise"] == 0.0 for f in frames_p),
   f"sealed {seen_p['sealed']['PUMP']} of {len(frames_p) - 1}")
ok("seal arm: the compressor rides through its own check-valve sealing",
   seen_p["sealed"]["COMP"] > 0,
   f"comp sealed {seen_p['sealed']['COMP']}")

# =========================== undeclared twin ===============================
twin = drop_block(BASE, "stationMach")
rc, out_t = run_text(twin)
ok("undeclared twin ran", rc == 0, f"rc={rc}")
ft = parse(out_t)
ok("undeclared twin prints no stationMach row",
   " stationMach " not in out_t and all(len(f["mach"]) == 0 for f in ft))
ok("undeclared twin keeps its frames",
   len(ft) == len(frames))
ok("station machinery drives the network (declared != twin pressure)",
   abs(ft[-1]["nodes"]["B"][0] - frames[-1]["nodes"]["B"][0]) > 1e3,
   f"twin {ft[-1]['nodes']['B'][0]:.6g} declared "
   f"{frames[-1]['nodes']['B'][0]:.6g}")

# =========================== loud refusals =================================
def refuse(name, text, needle):
    rc, out = run_text(text)
    ok(f"refuses {name}", rc != 0 and needle in out,
       f"rc={rc} needle={'hit' if needle in out else 'miss'}")


refuse("an unknown machine key",
       BASE.replace("        units 2;\n        shutoffHead 20;",
                    "        units 2;\n        wobble 1;\n"
                    "        shutoffHead 20;"),
       "declares unknown key 'wobble'")
refuse("a machine without kind",
       BASE.replace("        kind pump;\n", ""),
       "needs pipe, kind and rate")
refuse("an unknown machine kind",
       BASE.replace("        kind pump;\n", "        kind turbine;\n"),
       "kind 'turbine': pump or compressor")
refuse("a non-positive units count",
       BASE.replace("        units 2;\n        shutoffHead 20;",
                    "        units 0;\n        shutoffHead 20;"),
       "units must be positive")
refuse("runTime without runUnits",
       BASE.replace("        speedTau 0.1;\n        running 2;",
                    "        speedTau 0.1;\n        runTime (0 1);\n"
                    "        running 2;"),
       "only one of the two")
refuse("both running and a run table",
       BASE.replace("        speedTau 0.1;\n        running 2;",
                    "        speedTau 0.1;\n        running 2;\n"
                    "        runTime (0 1);\n        runUnits (2 2);"),
       "one running-units schedule")
refuse("a descending runTime",
       BASE.replace("        speedTau 0.1;\n        running 2;\n"
                    "        checkValve true;\n    }\n    COMP",
                    "        speedTau 0.1;\n"
                    "        runTime (0 1 0.5);\n"
                    "        runUnits (2 2 2);\n"
                    "        checkValve true;\n    }\n    COMP"),
       "runTime must be non-negative and ascending")
refuse("runUnits above the installed count",
       BASE.replace("        speedTau 0.1;\n        running 2;",
                    "        speedTau 0.1;\n        runTime (0 1);\n"
                    "        runUnits (3 2);"),
       "runUnits must be in [0, units]")
refuse("running above the installed count",
       BASE.replace("        running 2;\n        checkValve true;\n"
                    "    }\n    COMP",
                    "        running 3;\n        checkValve true;\n"
                    "    }\n    COMP"),
       "running must be in [0, units]")
refuse("a non-positive rate",
       BASE.replace("        rate 0.02;\n", "        rate 0;\n"),
       "rate must be positive")
refuse("a non-positive speed",
       BASE.replace("        speed0 1;\n        speedCmd 1.2;",
                    "        speed0 0;\n        speedCmd 1.2;"),
       "speeds must be positive")
refuse("a negative speedCmdTime",
       BASE.replace("        speedCmdTime 0.3;",
                    "        speedCmdTime -0.1;"),
       "speedCmdTime must be >= 0")
refuse("a negative speedTau",
       BASE.replace("        speedTau 0.1;", "        speedTau -0.1;"),
       "speedTau must be >= 0")
refuse("a pump without shutoffHead",
       BASE.replace("        shutoffHead 20;\n        headAtRate 8;",
                    "        headAtRate 8;"),
       "pump needs shutoffHead and headAtRate")
refuse("a non-positive pump shutoffHead",
       BASE.replace("        shutoffHead 20;", "        shutoffHead 0;"),
       "shutoffHead must be positive")
refuse("a pump headAtRate at or above shutoffHead",
       BASE.replace("        headAtRate 8;", "        headAtRate 20;"),
       "headAtRate must be in [0, shutoffHead)")
refuse("a pump with a compressor key",
       BASE.replace("        speedTau 0.1;\n        running 2;",
                    "        speedTau 0.1;\n        surgeFlow 0.01;\n"
                    "        running 2;"),
       "pump declares compressor key 'surgeFlow'")
refuse("a compressor with a pump key",
       BASE.replace("        shutoffRise 2.0e5;",
                    "        shutoffHead 20;\n        shutoffRise 2.0e5;"),
       "compressor declares pump key 'shutoffHead'")
refuse("a compressor with series",
       BASE.replace("        kind compressor;\n        units 2;",
                    "        kind compressor;\n        units 2;\n"
                    "        series true;"),
       "compressor declares series")
refuse("a compressor without shutoffRise",
       BASE.replace("        shutoffRise 2.0e5;\n", ""),
       "compressor needs shutoffRise and riseAtRate")
refuse("a compressor riseAtRate at or above shutoffRise",
       BASE.replace("        riseAtRate 0.8e5;", "        riseAtRate 2.0e5;"),
       "riseAtRate must be in [0, shutoffRise)")
refuse("a negative surgeFlow",
       BASE.replace("        surgeFlow 0.02;", "        surgeFlow -0.01;"),
       "surgeFlow must be >= 0")
refuse("a non-positive recycleGain",
       BASE.replace("        recycleGain 1.0;", "        recycleGain 0;"),
       "recycleGain must be positive")
refuse("a negative recycleMax",
       BASE.replace("        recycleMax 0.03;", "        recycleMax -0.01;"),
       "recycleMax must be >= 0")
refuse("two machines on one pipe",
       BASE.replace("        pipe P2;", "        pipe P1;"),
       "targeted by two wellbore elements")
refuse("a machine on an unknown pipe",
       BASE.replace("        pipe P1;", "        pipe P9;"),
       "targets unknown pipe 'P9'")
refuse("an empty stationMach block",
       drop_block(BASE, "stationMach") + "\nstationMach { }\n",
       "declares no machine")
refuse("steadyState ON with station machinery",
       BASE.replace("fluid { rho 850; mu 5; }",
                    "options { steadyState ON; }\nfluid { rho 850; mu 5; }"),
       "stationMach")
refuse("checkpoint with station machinery",
       BASE + "\ncheckpoint { prefix \"/tmp/stm_cp\"; every 10; }\n",
       "does not carry reservoir/annulus/bop/netControl/wellbore-device")

print()
if FAILS:
    print(f"{len(FAILS)} FAILED:")
    for f in FAILS:
        print("  -", f)
    sys.exit(1)
print("all station-machinery checks passed")
