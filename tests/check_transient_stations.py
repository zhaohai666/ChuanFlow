#!/usr/bin/env python3
"""5.535 (STATIONVES): transient station vessels on the lumped transient
network (chflow-1d-transient).

usage: check_transient_stations.py <solver> <case.dict>

A top-level `station { <name> { node <free node>; area <m2>;
liquidOutlet { model level; setpoint; gain; max; }  OR
               { model drain; rate; deadband; }
gasOutlet { pressure; conductance; } capacity <m3>; highLevel <m>; } }`
block turns a free node into a process vessel: the node shell is the vessel,
its mobile liquid volume is the holdup (level L = vL / area), the liquid
outlet drains from the node's inventory and continuity at the rate latched
at step entry from the committed level
    level: qbar = clamp(gain (L - setpoint), 0, max)
    drain: qbar = rate while L > deadband else 0
(the actual off-take is capped at the liquid the vessel holds), the gas
outlet is a back-pressure valve implicit in the pressure Newton row
    qG = conductance * max(p - pressure, 0)
sealed by a latched high-level trip (committed L >= highLevel), and liquid
above `capacity` carries over with the gas.

The checker replays the whole march from the printed 17-digit station rows
and the 12-digit node/pipe rows: the two outlet laws, the holdup transport
(upwind fluxes + sources), the capacity carry-over, every cumulative
integrator, the high-level trip latch, and the node pressure row's storage
vs. flux balance (the station terms must be in the Newton row, not bolted on
after the solve). It exercises the trip arm, the drain deadband on/off arm,
the off-take cap arm, the absent outlet arms, the undeclared twin and every
loud refusal.
"""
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
DT = 0.002
VOL = {"SEP": 1.0, "SC": 1.0}
BULK = {"SEP": 2.0e8, "SC": 2.0e8}
NODE_VOL = dict(VOL)
FIXED = {"A": 2.0e5, "B": 1.0e5}
PIPES = [("In", "A", "SEP"), ("Mid", "SEP", "SC"), ("Out", "SC", "B")]
SRC_TOTAL = {"SEP": 0.01, "SC": 0.02}   # node -> total volumetric source
SRC_LIQ = {"SEP": 0.01, "SC": 0.02}     # node -> liquid share (fraction 1)
SEP = dict(node="SEP", area=1.0, kind="level", setpoint=0.4, gain=0.05,
           maxRate=0.01, deadband=0.0, rate=0.0, gas=True,
           gasP=1.42e5, gasC=5.0e-7, capacity=1.0, trip=0.8)
SC = dict(node="SC", area=1.0, kind="drain", setpoint=0.0, gain=0.0,
          maxRate=0.0, deadband=0.1, rate=0.002, gas=True,
          gasP=1.35e5, gasC=5.0e-7, capacity=0.51, trip=0.8)


def parse(out):
    """Collect frames: t, nodes {name: (p, alpha)}, pipes {name: q},
    stations {name: dict}."""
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
                       "stations": {}}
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
        elif tok[0] == "station":
            d = {"name": tok[1], "node": tok[3]}
            for key in ("level", "vliq", "vgas", "qliq", "qgas", "qcarry",
                        "cumliq", "cumgas", "cumcarry"):
                d[key] = float(tok[tok.index(key) + 1])
            d["trip"] = int(tok[tok.index("trip") + 1])
            d["alarm"] = int(tok[tok.index("alarm") + 1])
            cur["stations"][tok[1]] = d
    return frames


def qbar_of(st, Lprev):
    """The step-entry latched liquid off-take law (before the holdup cap)."""
    if st["kind"] == "level":
        u = st["gain"] * (Lprev - st["setpoint"])
        return min(st["maxRate"], max(0.0, u))
    return st["rate"] if Lprev > st["deadband"] else 0.0


def replay(frames, stations, tag):
    """Independent replay of every station vessel and the node pressure row.
    Returns a stats dict with the worst mismatches and observed-arm counts."""
    worst = {"law": 0.0, "mass": 0.0, "carry": 0.0, "gas": 0.0,
             "cum": 0.0, "row": 0.0, "level": 0.0, "vgas": 0.0,
             "trip": 0.0}
    seen = {"level_max": 0, "level_mid": 0, "drain_on": 0, "drain_off": 0,
            "cap_q": 0, "carry": 0, "trip": 0, "vent": 0, "sealed": 0,
            "zero_qliq": 0}
    for n in range(1, len(frames)):
        f0, f = frames[n - 1], frames[n]
        # ---- holdup transport: upwind liquid flux at the committed rates ---
        alpha_prev = {nm: 0.0 for nm in f0["nodes"]}
        for nm, st in stations.items():
            alpha_prev[st["node"]] = f0["stations"][nm]["vliq"] / VOL[st["node"]]
        oldL = {nm: 0.0 for nm in f0["nodes"]}
        for nm, st in stations.items():
            oldL[st["node"]] = f0["stations"][nm]["vliq"]
        for pname, frm, to in PIPES:
            q = f["pipes"][pname]
            if q >= 0:
                fl = DT * q * alpha_prev[frm]
                oldL[to] += fl
                oldL[frm] -= fl
            else:
                fl = DT * (-q) * alpha_prev[to]
                oldL[frm] += fl
                oldL[to] -= fl
        for nm, st in stations.items():
            nd = st["node"]
            s0 = f0["stations"][nm]
            s = f["stations"][nm]
            vL_pre = oldL[nm] + DT * SRC_LIQ.get(nd, 0.0)
            Lprev = s0["vliq"] / st["area"]
            qbar = qbar_of(st, Lprev)
            if st["kind"] == "level":
                if abs(qbar - st["maxRate"]) < 1e-15:
                    seen["level_max"] += 1
                elif qbar > 0:
                    seen["level_mid"] += 1
            else:
                if qbar > 0:
                    seen["drain_on"] += 1
                else:
                    seen["drain_off"] += 1
            # actual off-take: capped at the liquid the vessel holds
            qact = min(qbar, (vL_pre / DT if vL_pre > 0 else 0.0))
            worst["law"] = max(worst["law"], abs(s["qliq"] - qact))
            if qact > 0 and qact < qbar - 1e-15:
                seen["cap_q"] += 1
            if abs(s["qliq"]) < 1e-15:
                seen["zero_qliq"] += 1
            drained = DT * qact
            vL_after = vL_pre - drained
            carry_vol = max(0.0, vL_after - st["capacity"])
            vL_new = min(vL_after, st["capacity"])
            worst["mass"] = max(worst["mass"], abs(s["vliq"] - vL_new))
            # cumulative off-take increment
            worst["cum"] = max(
                worst["cum"],
                abs((s["cumliq"] - s0["cumliq"]) - DT * s["qliq"]))
            # carry-over: volume, rate, and the equality witness at the cap
            cvol = s["cumcarry"] - s0["cumcarry"]
            worst["carry"] = max(worst["carry"],
                                 abs(cvol - carry_vol),
                                 abs(DT * s["qcarry"] - cvol))
            if carry_vol > 0:
                seen["carry"] += 1
                worst["carry"] = max(worst["carry"],
                                     abs(s["vliq"] - st["capacity"]))
            elif s["vliq"] > st["capacity"] + 1e-12:
                worst["carry"] = max(worst["carry"],
                                     s["vliq"] - st["capacity"])
            # gas vent law and its integrator
            p = f["nodes"][nd][0]
            qg = 0.0
            if st["gas"] and not s["trip"]:
                qg = st["gasC"] * max(p - st["gasP"], 0.0)
            worst["gas"] = max(worst["gas"], abs(s["qgas"] - qg))
            worst["cum"] = max(
                worst["cum"],
                abs((s["cumgas"] - s0["cumgas"]) - DT * s["qgas"]))
            if qg > 0:
                seen["vent"] += 1
            if s["trip"] and st["gas"] and p > st["gasP"]:
                seen["sealed"] += 1
            # geometry identities: level, gas space, node alpha
            worst["level"] = max(worst["level"],
                                 abs(s["level"] - s["vliq"] / st["area"]))
            worst["vgas"] = max(worst["vgas"],
                                abs(s["vgas"] - (NODE_VOL[nd] - s["vliq"])),
                                abs(s["vliq"] - f["nodes"][nd][1]
                                    * NODE_VOL[nd]))
            # high-level alarm and trip latch
            alarm = 1 if s["level"] >= st["trip"] else 0
            if alarm != s["alarm"]:
                worst["trip"] = max(worst["trip"], 1.0)
            trip_exp = s0["trip"] or (
                1 if s0["level"] >= st["trip"] else 0)
            if int(bool(trip_exp)) != s["trip"]:
                worst["trip"] = max(worst["trip"], 2.0)
            if s["trip"]:
                seen["trip"] += 1
        # ---- the free nodes' pressure rows include the station terms ------
        stor_fac = {nd: VOL[nd] / (BULK[nd] * DT) for nd in VOL}
        for nd in VOL:
            p0 = f0["nodes"][nd][0]
            p1 = f["nodes"][nd][0]
            stor = stor_fac[nd] * (p1 - p0)
            sum_in = SRC_TOTAL.get(nd, 0.0)
            for pname, frm, to in PIPES:
                q = f["pipes"][pname]
                if to == nd:
                    sum_in += q
                if frm == nd:
                    sum_in -= q
            for nm, st in stations.items():
                if st["node"] != nd:
                    continue
                s0 = f0["stations"][nm]
                s = f["stations"][nm]
                # the row carries the latched (uncapped) off-take and the gas
                # vent the committed step booked
                sum_in -= qbar_of(st, s0["vliq"] / st["area"])
                sum_in -= s["qgas"]
            res = stor - sum_in
            worst["row"] = max(worst["row"], abs(res))
    return worst, seen


def check_case(out, stations, tag):
    frames = parse(out)
    ok(f"{tag}: {len(frames)} frames parsed",
       len(frames) > 1, f"{len(frames)}")
    per = [len(f["stations"]) for f in frames]
    ok(f"{tag}: one station row per vessel per frame",
       all(c == len(stations) for c in per),
       f"min {min(per)} max {max(per)}")
    ok(f"{tag}: frame clock is n*dt",
       all(abs(f["t"] - n * DT) < 1e-12 for n, f in enumerate(frames)))
    worst, seen = replay(frames, stations, tag)
    ok(f"{tag}: liquid off-take law replayed",
       worst["law"] < 1e-9, f"max {worst['law']:.3e}")
    ok(f"{tag}: oil holdup transport + drain + carry-over replayed",
       worst["mass"] < 1e-9, f"max {worst['mass']:.3e}")
    ok(f"{tag}: carry-over volume/rate and capacity pin replayed",
       worst["carry"] < 1e-9, f"max {worst['carry']:.3e}")
    ok(f"{tag}: gas back-pressure valve replayed",
       worst["gas"] < 1e-9, f"max {worst['gas']:.3e}")
    ok(f"{tag}: cumulative integrators replayed",
       worst["cum"] < 1e-10, f"max {worst['cum']:.3e}")
    ok(f"{tag}: level / gas space / node alpha identities",
       worst["level"] < 1e-12 and worst["vgas"] < 1e-9,
       f"level {worst['level']:.3e} vgas {worst['vgas']:.3e}")
    ok(f"{tag}: high-level alarm + latched trip replay",
       worst["trip"] == 0.0, f"worst {worst['trip']}")
    ok(f"{tag}: free-node pressure rows carry the station terms",
       worst["row"] < 1e-6, f"max residual {worst['row']:.3e}")
    return frames, seen


def drop_block(text, keyword):
    """Remove a top-level `keyword { ... }` block (brace-matched)."""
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


def drop_subblock(text, key):
    """Remove one `key { ... }` sub-block (first occurrence, brace-matched)."""
    m = re.search(r"\n[ \t]*" + key + r"\s*\{", text)
    if not m:
        raise SystemExit(f"drop_subblock: no {key}")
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
frames, seen = check_case(out, {"SEP": SEP, "SC": SC}, "main")
end = frames[-1]["stations"]
ok("main: SEP leaves the max clamp and runs proportional",
   seen["level_max"] > 0 and seen["level_mid"] > 0
   and abs(end["SEP"]["qliq"] - 0.01) > 1e-6 and end["SEP"]["qliq"] < 0.01,
   f"max {seen['level_max']} mid {seen['level_mid']} "
   f"end {end['SEP']['qliq']}")
ok("main: SEP draws down toward its setpoint",
   end["SEP"]["level"] < 0.6 - 1e-3 and end["SEP"]["level"] > 0.4,
   f"L_end {end['SEP']['level']}")
ok("main: SEP vents above its back-pressure setpoint",
   seen["vent"] > 0 and end["SEP"]["qgas"] > 0)
ok("main: SC fills to capacity and carries over",
   seen["carry"] > 0 and abs(end["SC"]["vliq"] - SC["capacity"]) < 1e-12
   and end["SC"]["qcarry"] > 0 and end["SC"]["cumcarry"] > 0,
   f"vliq {end['SC']['vliq']} qcarry {end['SC']['qcarry']}")
ok("main: SC drain runs on its deadband",
   seen["drain_on"] > 0 and abs(end["SC"]["qliq"] - SC["rate"]) < 1e-12)
ok("main: no trip, no alarm in the declared case",
   all(f["stations"][nm]["trip"] == 0 and f["stations"][nm]["alarm"] == 0
       for f in frames for nm in ("SEP", "SC")))

# =========================== undeclared twin ===============================
twin = drop_block(BASE, "station")
rc, out_t = run_text(twin)
ok("undeclared twin ran", rc == 0, f"rc={rc}")
ft = parse(out_t)
ok("undeclared twin prints no station row",
   " station " not in out_t and all(len(f["stations"]) == 0 for f in ft))
ok("undeclared twin keeps its frames",
   len(ft) == len(frames) and abs(ft[-1]["t"] - frames[-1]["t"]) < 1e-12)
# and the twin is genuinely a different trajectory: the vessel off-take moves
# the node pressure, so the declared case's SC pressure differs
ok("station terms drive the network (declared != twin pressure)",
   abs(ft[-1]["nodes"]["SC"][0] - frames[-1]["nodes"]["SC"][0]) > 1.0,
   f"twin {ft[-1]['nodes']['SC'][0]} declared "
   f"{frames[-1]['nodes']['SC'][0]}")

# =========================== trip arm ======================================
trip_txt = BASE.replace("capacity 0.51;\n        highLevel 0.8;",
                        "capacity 0.51;\n        highLevel 0.505;")
ok("trip arm variant built", trip_txt != BASE)
rc, out = run_text(trip_txt)
ok("trip arm ran", rc == 0, f"rc={rc}")
scr = dict(SC)
scr["trip"] = 0.505
frames, seen = check_case(out, {"SEP": SEP, "SC": scr}, "trip")
trips = [f["stations"]["SC"]["trip"] for f in frames]
first = trips.index(1) if 1 in trips else -1
ok("trip arm: SC trips once the level reaches highLevel",
   first > 0, f"first trip frame {first}")
ok("trip arm: trip is latched (never resets)",
   all(v == 1 for v in trips[first:]))
ok("trip arm: alarm witnesses the threshold crossing (trip latches a step "
   "later from the committed level)",
   frames[first]["stations"]["SC"]["alarm"] == 1
   and frames[first - 1]["stations"]["SC"]["alarm"] == 1
   and frames[first - 2]["stations"]["SC"]["alarm"] == 0,
   f"L {frames[first - 1]['stations']['SC']['level']}")
ok("trip arm: gas outlet seals after the trip and stays sealed",
   seen["sealed"] > 0 and all(
       abs(f["stations"]["SC"]["qgas"]) < 1e-15 for f in frames[first:]),
   f"sealed frames {seen['sealed']}")
ok("trip arm: pressure builds against the sealed outlet",
   frames[-1]["nodes"]["SC"][0] > frames[first]["nodes"]["SC"][0] + 100.0,
   f"{frames[first]['nodes']['SC'][0]} -> "
   f"{frames[-1]['nodes']['SC'][0]}")
ok("trip arm: cumulative vent stops growing after the trip",
   abs(frames[-1]["stations"]["SC"]["cumgas"]
       - frames[first]["stations"]["SC"]["cumgas"]) < 1e-12)

# =========================== deadband bang-bang arm ========================
dead_txt = BASE.replace("liquidOutlet { model drain; rate 0.002; deadband 0.1; }",
                        "liquidOutlet { model drain; rate 0.05; deadband 0.5; }")
ok("deadband variant built", dead_txt != BASE)
rc, out = run_text(dead_txt)
ok("deadband arm ran", rc == 0, f"rc={rc}")
scd = dict(SC)
scd.update(rate=0.05, deadband=0.5)
frames, seen = check_case(out, {"SEP": SEP, "SC": scd}, "deadband")
ok("deadband arm: SC drain switches both off and on",
   seen["drain_off"] > 0 and seen["drain_on"] > 0,
   f"on {seen['drain_on']} off {seen['drain_off']}")

# =========================== off-take cap arm ==============================
cap_txt = BASE.replace("liquidOutlet { model drain; rate 0.002; deadband 0.1; }",
                       "liquidOutlet { model drain; rate 5.0; deadband 0.0; }")
ok("cap variant built", cap_txt != BASE)
rc, out = run_text(cap_txt)
ok("cap arm ran", rc == 0, f"rc={rc}")
scc = dict(SC)
scc.update(rate=5.0, deadband=0.0)
frames, seen = check_case(out, {"SEP": SEP, "SC": scc}, "cap")
ok("cap arm: SC off-take is capped at the holdup it actually holds",
   seen["cap_q"] > 0 and seen["zero_qliq"] > 0
   and frames[-1]["stations"]["SC"]["vliq"] < 0.02,
   f"cap frames {seen['cap_q']} vliq_end "
   f"{frames[-1]['stations']['SC']['vliq']}")
ok("cap arm: an emptied slug catcher carries nothing over",
   seen["carry"] == 0 and frames[-1]["stations"]["SC"]["cumcarry"] == 0)

# =========================== absent outlet arms ============================
nogas_txt = BASE.replace(
    "        gasOutlet { pressure 1.42e5; conductance 5.0e-7; }\n"
    "        highLevel 0.8;\n"
    "    }\n"
    "    SC",
    "        highLevel 0.8;\n"
    "    }\n"
    "    SC")
ok("no-gas variant built", nogas_txt != BASE)
rc, out = run_text(nogas_txt)
ok("no-gas arm ran", rc == 0, f"rc={rc}")
sepn = dict(SEP)
sepn["gas"] = False
frames, seen = check_case(out, {"SEP": sepn, "SC": SC}, "nogas")
ok("no-gas arm: SEP never vents and its pressure rises",
   all(abs(f["stations"]["SEP"]["qgas"]) < 1e-15 for f in frames)
   and seen["vent"] > 0  # SC still vents
   and frames[-1]["nodes"]["SEP"][0] > 1.5e5 + 1e3,
   f"p_end {frames[-1]['nodes']['SEP'][0]}")

nolq_txt = drop_subblock(BASE, "liquidOutlet")
ok("no-liquid variant built", nolq_txt != BASE)
rc, out = run_text(nolq_txt)
ok("no-liquid arm ran", rc == 0, f"rc={rc}")
# the first liquidOutlet removed is SEP's; SC keeps its drain
sepn2 = dict(SEP)
sepn2.update(kind="none")
frames, seen = check_case(out, {"SEP": sepn2, "SC": SC}, "nolq")
ok("no-liquid arm: SEP holds its liquid (no off-take at all)",
   all(abs(f["stations"]["SEP"]["qliq"]) < 1e-15 for f in frames)
   and frames[-1]["stations"]["SEP"]["level"]
   > frames[0]["stations"]["SEP"]["level"])

# =========================== loud refusals =================================
def refuse(name, text, needle):
    rc, out = run_text(text)
    ok(f"refuses {name}", rc != 0 and needle in out,
       f"rc={rc} needle={'hit' if needle in out else 'miss'}")


refuse("an unknown vessel key",
       BASE.replace("capacity 0.51;", "capacity 0.51;\n        foo 1;"),
       "declares unknown key 'foo'")
refuse("a vessel without node/area",
       BASE.replace("        node SEP;\n        area 1.0;\n", ""),
       "needs node and area")
refuse("a non-positive area",
       BASE.replace("        area 1.0;\n        liquidOutlet { model level",
                    "        area 0;\n        liquidOutlet { model level"),
       "area must be positive")
refuse("a level outlet without max",
       BASE.replace("setpoint 0.4; gain 0.05; max 0.01;",
                    "setpoint 0.4; gain 0.05;"),
       "level needs setpoint, gain and max")
refuse("a level outlet with drain keys",
       BASE.replace("setpoint 0.4; gain 0.05; max 0.01;",
                    "setpoint 0.4; gain 0.05; max 0.01; deadband 0.1;"),
       "level model takes no rate or deadband")
refuse("a drain outlet without rate",
       BASE.replace("liquidOutlet { model drain; rate 0.002; deadband 0.1; }",
                    "liquidOutlet { model drain; deadband 0.1; }"),
       "drain needs rate")
refuse("an unknown outlet model",
       BASE.replace("liquidOutlet { model drain;",
                    "liquidOutlet { model weir;"),
       "level or drain")
refuse("a gas outlet without conductance",
       BASE.replace("gasOutlet { pressure 1.42e5; conductance 5.0e-7; }",
                    "gasOutlet { pressure 1.42e5; }"),
       "gasOutlet needs pressure and conductance")
refuse("an unknown gas outlet key",
       BASE.replace("gasOutlet { pressure 1.42e5; conductance 5.0e-7; }",
                    "gasOutlet { pressure 1.42e5; conductance 5.0e-7;"
                    " valve 1; }"),
       "gasOutlet declares unknown key 'valve'")
refuse("a non-positive capacity",
       BASE.replace("capacity 0.51;", "capacity 0;"),
       "capacity must be positive")
refuse("a non-positive highLevel",
       BASE.replace("capacity 0.51;\n        highLevel 0.8;",
                    "capacity 0.51;\n        highLevel 0;"),
       "highLevel must be positive")
refuse("a capacity above the node volume",
       BASE.replace("capacity 0.51;", "capacity 2.0;"),
       "capacity exceeds its node volume")
refuse("two vessels on one node",
       BASE.replace("    SC\n    {\n        node SC;",
                    "    EXTRA\n    {\n        node SEP;\n        area 1.0;\n"
                    "    }\n    SC\n    {\n        node SC;"),
       "carries two station vessels")
refuse("a vessel on a fixedPressure node",
       BASE.replace("        node SC;", "        node A;"),
       "is a fixedPressure port")
refuse("a vessel on a node with no bulkModulus",
       BASE.replace("SC  { volume 1.0; bulkModulus 2.0e8; pressure 1.4e5;",
                    "SC  { volume 1.0; pressure 1.4e5;"),
       "has no bulkModulus")
refuse("checkpoint with a station vessel",
       BASE + "\ncheckpoint { prefix \"/tmp/st_cp\"; every 10; }\n",
       "does not carry reservoir/annulus/bop/netControl/wellbore-device")
refuse("steadyState ON with a station vessel",
       BASE.replace("fluid { rho 850; mu 20; }",
                    "options { steadyState ON; }\nfluid { rho 850; mu 20; }"),
       "station vessels")

print()
if FAILS:
    print(f"{len(FAILS)} FAILED:")
    for f in FAILS:
        print("  -", f)
    sys.exit(1)
print("all station-vessel checks passed")
