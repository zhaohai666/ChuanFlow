#!/usr/bin/env python3
"""5.732 (TRJSON) -- transient structured result document checker.

`output { json <path>; }` in chflow-1d-transient writes one JSON document
(kind chuanflow-transient-result) built from the same readout structs the
per-frame stdout lines print from. For every arm the checker runs the case
without the block, with the block (holding the document against the printed
text) and twice with the block (byte-determinism), and checks the contract:

  A. transientBlowdown -- core only: envelope, meta, status == the printed
     frame count / `transient solved: steps=` line / final clock; the five
     always-present series (nodes / pipes / volumes / branches / global)
     equal the printed `node` / `pipe` / `volumeOut` / `branchOut` /
     `globalOut` lines; no optional series, no events key, T is null.

  B. transientAdaptiveCfl -- the adaptive march: meta.adaptive true, frame
     and step counts of the adaptive trace.

  C. transientResultJson (energy + tracers + leak) -- meta.energy true, the
     node T column equals the printed `node ... T` tokens, tracerAge /
     tracerOut / leakOut equal their lines.

  D. device arms -- every optional family equals the printed lines:
       transientWellCoup            reservoir, reservoirDep, station,
                                    pumpOut, wellOut, nodeOut
       transientStationMach         stationMach
       transientWellControlDistributed  annulus, bop, valveOut
       transientNetworkPigging      pig, pigOut, events.pigArrivals
       transientEndController       ctrl, ctrlOut, sourceOut
       transientWellboreEquipment   pipes sssv/choke/esp columns, pumpOut,
                                    sourceOut
       transientShutInAlias         events.shutIn, valveOut
       transientNetControl          netControl, sourceOut
       transientBetaMomentum        pipes dpConv column
       transientYieldStaticHold     pipes staticHold column

  E. contract: stdout byte-identical with and without the block; two runs
     write byte-identical JSON; absent block writes no file; an empty output
     block writes no file; an unopenable path is refused loud; an unknown key
     in output{} is refused loud; the loopDyn solver refuses a json output
     loud; strict JSON (no NaN/Infinity tokens; non-finite -> null); uniform
     table envelope (kind chuanflow-results-table, version 1, columns/rows,
     row key set == column key set, column keys == the pinned schema).

Usage: python3 tests/check_transient_result_json.py [exe]
"""
import json
import os
import shutil
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
DEFAULT_EXE = "/Users/haizai/project/ChuanFlow/build/src/1d/apps/chflow-1d-transient"
CASES = os.path.join(HERE, "cases")
EXE = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else DEFAULT_EXE

fails = []
accepted = 0


def check(name, cond, detail=""):
    global accepted
    print(f"{'ok:  ' if cond else 'FAIL:'} {name} {detail}")
    if cond:
        accepted += 1
    else:
        fails.append(name)


def near(got, want, rtol=1e-11, atol=1e-14):
    if got is None or want is None:
        return got is want
    return abs(got - want) <= rtol * max(abs(want), 1.0) + atol


def run_text(text, tag="case"):
    d = tempfile.mkdtemp(prefix="cf732_")
    path = os.path.join(d, tag + ".dict")
    with open(path, "w", encoding="utf-8") as f:
        f.write(text)
    p = subprocess.run([EXE, path], capture_output=True, text=True, cwd=d)
    return p.returncode, (p.stdout or "") + (p.stderr or ""), d


def read_case(name):
    with open(os.path.join(CASES, name, "case.dict"), encoding="utf-8") as f:
        return f.read()


def with_output(text, json_path):
    return text + f'\noutput {{ json "{json_path}"; }}\n'


def load_json_strict(path):
    """Parse the file rejecting NaN/Infinity tokens (they must be null)."""
    with open(path, encoding="utf-8") as f:
        raw = f.read()

    def bad(tok):
        raise ValueError("non-standard JSON token: " + tok)

    return json.loads(raw, parse_constant=bad), raw


# ---------------------------------------------------------------------------
# stdout token parsing
# ---------------------------------------------------------------------------
def parse_frames(out):
    """Split the transient trace into reported frames and the solved line."""
    frames = []
    cur = None
    solved = None
    for raw in out.splitlines():
        if not raw.startswith("[chflow]"):
            continue
        t = raw[len("[chflow]"):].split()
        if not t:
            continue
        if t[0] == "t" and len(t) == 2:
            cur = {"t": float(t[1]), "lines": []}
            frames.append(cur)
        elif t[0] == "transient" and len(t) >= 3 and t[1] == "solved:":
            solved = int(t[2].split("=")[1])
        elif cur is not None:
            cur["lines"].append(t)
    return frames, solved


def kv(tokens, i):
    d = {}
    while i + 1 < len(tokens):
        d[tokens[i]] = tokens[i + 1]
        i += 2
    return d


def flag(s):
    return s == "1"


# ---------------------------------------------------------------------------
# pinned schema: table name -> ordered column keys
# ---------------------------------------------------------------------------
SCHEMA = {
    "nodes": ["t", "node", "p", "alpha", "hydrate", "T"],
    "pipes": ["t", "pipe", "q", "dpConv", "staticHold", "sssvK", "sssvSealed",
              "chokeK", "espSpeed", "espHead"],
    "volumes": ["t", "node", "volume", "hol", "behyd", "al"],
    "branches": ["t", "pipe", "dpbr", "dpfbr", "dpgbr", "dpabr", "meanptbrct",
                 "totrho", "totmass"],
    "global": ["t", "rmlgt", "rmtot0", "rmdel", "absMassErr", "relMassErr",
               "nintgr", "volgbl", "ht"],
    "reservoir": ["t", "name", "node", "q", "gasq", "vol", "gasvol", "ub",
                  "dp", "killmud", "sidpp"],
    "reservoirDep": ["t", "name", "pressure", "storage", "produced"],
    "station": ["t", "name", "node", "level", "vliq", "vgas", "qliq", "qgas",
                "qcarry", "cumliq", "cumgas", "cumcarry", "trip", "alarm"],
    "stationMach": ["t", "name", "pipe", "kind", "units", "speed", "rise",
                    "recycle", "surge", "sealed"],
    "annulus": ["t", "name", "seg", "z", "alphaG", "vM", "p", "T", "dpf"],
    "bop": ["t", "name", "pos", "kv", "q", "pTop"],
    "pig": ["t", "pipe", "x", "v", "front", "out", "arrived"],
    "pigOut": ["t", "pipe", "zpig", "zzpig", "upig", "upigavrg", "remdist",
               "remtime", "tlaunched", "status", "mass", "dp", "dyn"],
    "tracerAge": ["t", "pipe", "slot", "age"],
    "tracerOut": ["t", "pipe", "slot", "species", "conc", "age", "mass",
                  "rate"],
    "ctrl": ["t", "pipe", "opening", "tripped", "sent", "selected"],
    "ctrlOut": ["t", "pipe", "measvar", "pmcas", "setpvar", "errvar",
                "intgvar", "saturated", "ratelimited", "activated", "mode"],
    "valveOut": ["t", "pipe", "kv", "gvalve", "valvdp", "uvalve", "pvalve",
                 "arch"],
    "leakOut": ["t", "pipe", "lmlkg", "gtleak", "qtleak", "ptleak", "wlleak"],
    "pumpOut": ["t", "pipe", "pumpspeed", "pumphead", "pumpdp", "pumpqt",
                "pumpgt", "pumphp"],
    "wellOut": ["t", "name", "node", "ptres", "gtwell", "cggwell", "glwell"],
    "nodeOut": ["t", "name", "node", "ptbou", "gtbou", "ggbou", "glthlbou",
                "dggdpb", "dglthldpb", "dpbdgg", "dpbdglthl"],
    "sourceOut": ["t", "src", "node", "q", "gtsour", "glsour", "cggsour",
                  "ptsour"],
    "netControl": ["t", "name", "meas", "setpoint", "error", "opening"],
    # events group
    "pigArrivals": ["t", "pipe", "x", "v", "front", "out"],
    "shutIn": ["t", "kind", "name", "phase", "value"],
}
CORE = ["nodes", "pipes", "volumes", "branches", "global"]
EVENTS = {"pigArrivals", "shutIn"}


# ---------------------------------------------------------------------------
# expected rows straight from the printed tokens
# ---------------------------------------------------------------------------
def build_expected(frames):
    """Return {table: [row dict]} built from the printed token lines."""
    exp = {name: [] for name in SCHEMA}

    def each_frame_rows(table, fn):
        for fr in frames:
            fn(fr, exp[table])

    def nodes(fr, rows):
        for t in fr["lines"]:
            if t[0] != "node":
                continue
            d = kv(t, 2)
            rows.append({"t": fr["t"], "node": t[1], "p": float(d["p"]),
                         "alpha": float(d["alpha"]),
                         "hydrate": float(d["hydrate"]),
                         "T": float(d["T"]) if "T" in d else None})

    def pipes(fr, rows):
        cur = {}
        order = []
        for t in fr["lines"]:
            if t[0] != "pipe":
                continue
            name = t[1]
            if t[2] == "Q":
                cur[name] = {"t": fr["t"], "pipe": name, "q": float(t[3]),
                             "dpConv": None, "staticHold": None,
                             "sssvK": None, "sssvSealed": None,
                             "chokeK": None, "espSpeed": None,
                             "espHead": None}
                order.append(name)
            elif t[2] == "sssv":
                cur[name]["sssvK"] = float(t[4])
                cur[name]["sssvSealed"] = flag(t[6])
            elif t[2] == "choke":
                cur[name]["chokeK"] = float(t[4])
            elif t[2] == "esp":
                cur[name]["espSpeed"] = float(t[4])
                cur[name]["espHead"] = float(t[6])
            elif t[2] == "dpConv":
                cur[name]["dpConv"] = float(t[3])
            elif t[2] == "static" and t[3] == "hold":
                cur[name]["staticHold"] = flag(t[4])
        for name in order:
            rows.append(cur[name])

    def volumes(fr, rows):
        for t in fr["lines"]:
            if t[0] != "volumeOut":
                continue
            d = kv(t, 2)
            rows.append({"t": fr["t"], "node": t[1],
                         "volume": float(d["volume"]), "hol": float(d["hol"]),
                         "behyd": float(d["behyd"]), "al": float(d["al"])})

    def branches(fr, rows):
        for t in fr["lines"]:
            if t[0] != "branchOut":
                continue
            d = kv(t, 2)
            rows.append({"t": fr["t"], "pipe": t[1],
                         "dpbr": float(d["dpbr"]),
                         "dpfbr": float(d["dpfbr"]),
                         "dpgbr": float(d["dpgbr"]),
                         "dpabr": float(d["dpabr"]),
                         "meanptbrct": float(d["meanptbrct"]),
                         "totrho": float(d["totrho"]),
                         "totmass": float(d["totmass"])})

    def glob(fr, rows):
        for t in fr["lines"]:
            if t[0] != "globalOut":
                continue
            d = kv(t, 1)
            rows.append({"t": fr["t"], "rmlgt": float(d["RMLGT"]),
                         "rmtot0": float(d["RMTOT0"]),
                         "rmdel": float(d["RMDEL"]),
                         "absMassErr": float(d["ABSMASSERR"]),
                         "relMassErr": float(d["RELMASSERR"]),
                         "nintgr": float(d["NINTGR"]),
                         "volgbl": float(d["VOLGBL"]),
                         "ht": float(d["HT"])})

    def reservoir(fr, rows):
        for t in fr["lines"]:
            if t[0] != "reservoir":
                continue
            d = kv(t, 4)
            rows.append({"t": fr["t"], "name": t[1], "node": t[3],
                         "q": float(d["q"]), "gasq": float(d["gasq"]),
                         "vol": float(d["vol"]), "gasvol": float(d["gasvol"]),
                         "ub": flag(d["ub"]), "dp": float(d["dp"]),
                         "killmud": float(d["killmud"]),
                         "sidpp": float(d["sidpp"])})

    def reservoir_dep(fr, rows):
        for t in fr["lines"]:
            if t[0] != "reservoirDep":
                continue
            d = kv(t, 2)
            rows.append({"t": fr["t"], "name": t[1],
                         "pressure": float(d["pressure"]),
                         "storage": float(d["storage"]),
                         "produced": float(d["produced"])})

    def station(fr, rows):
        for t in fr["lines"]:
            if t[0] != "station":
                continue
            d = kv(t, 4)
            rows.append({"t": fr["t"], "name": t[1], "node": t[3],
                         "level": float(d["level"]),
                         "vliq": float(d["vliq"]),
                         "vgas": float(d["vgas"]),
                         "qliq": float(d["qliq"]),
                         "qgas": float(d["qgas"]),
                         "qcarry": float(d["qcarry"]),
                         "cumliq": float(d["cumliq"]),
                         "cumgas": float(d["cumgas"]),
                         "cumcarry": float(d["cumcarry"]),
                         "trip": flag(d["trip"]),
                         "alarm": flag(d["alarm"])})

    def station_mach(fr, rows):
        for t in fr["lines"]:
            if t[0] != "stationMach":
                continue
            d = kv(t, 6)
            rows.append({"t": fr["t"], "name": t[1], "pipe": t[3],
                         "kind": t[5], "units": float(d["units"]),
                         "speed": float(d["speed"]),
                         "rise": float(d["rise"]),
                         "recycle": float(d["recycle"]),
                         "surge": flag(d["surge"]),
                         "sealed": flag(d["sealed"])})

    def annulus(fr, rows):
        for t in fr["lines"]:
            if t[0] != "annulus":
                continue
            d = kv(t, 4)
            rows.append({"t": fr["t"], "name": t[1],
                         "seg": float(t[3]), "z": float(d["z"]),
                         "alphaG": float(d["alphaG"]),
                         "vM": float(d["vM"]), "p": float(d["p"]),
                         "T": float(d["T"]), "dpf": float(d["dpf"])})

    def bop(fr, rows):
        for t in fr["lines"]:
            if t[0] != "bop":
                continue
            d = kv(t, 2)
            rows.append({"t": float(d["t"]), "name": t[1],
                         "pos": float(d["pos"]), "kv": float(d["kv"]),
                         "q": float(d["q"]), "pTop": float(d["pTop"])})

    def pig(fr, rows):
        for t in fr["lines"]:
            if t[0] != "pig":
                continue
            d = kv(t, 2)
            rows.append({"t": float(d["t"]), "pipe": t[1],
                         "x": float(d["x"]), "v": float(d["v"]),
                         "front": float(d["front"]), "out": float(d["out"]),
                         "arrived": d["event"] == "ARRIVE"})

    def pig_out(fr, rows):
        for t in fr["lines"]:
            if t[0] != "pigOut":
                continue
            d = kv(t, 2)
            rows.append({"t": fr["t"], "pipe": t[1],
                         "zpig": float(d["zpig"]),
                         "zzpig": float(d["zzpig"]),
                         "upig": float(d["upig"]),
                         "upigavrg": float(d["upigavrg"]),
                         "remdist": float(d["remdist"]),
                         "remtime": float(d["remtime"]),
                         "tlaunched": float(d["tlaunched"]),
                         "status": float(d["status"]),
                         "mass": float(d["mass"]), "dp": float(d["dp"]),
                         "dyn": flag(d["dyn"])})

    def tracer_age(fr, rows):
        for t in fr["lines"]:
            if t[0] != "tracerAge":
                continue
            rows.append({"t": fr["t"], "pipe": t[1], "slot": float(t[2]),
                         "age": float(t[3])})

    def tracer_out(fr, rows):
        for t in fr["lines"]:
            if t[0] != "tracerOut":
                continue
            d = kv(t, 4)
            rows.append({"t": fr["t"], "pipe": t[1], "slot": float(t[2]),
                         "species": t[3], "conc": float(d["conc"]),
                         "age": float(d["age"]), "mass": float(d["mass"]),
                         "rate": float(d["rate"])})

    def ctrl(fr, rows):
        cur = {}
        order = []
        for t in fr["lines"]:
            if t[0] != "ctrl":
                continue
            pipe = t[1]
            if pipe not in cur:
                cur[pipe] = {"t": fr["t"], "pipe": pipe, "opening": None,
                             "tripped": None, "sent": None,
                             "selected": None}
                order.append(pipe)
            if t[2] == "opening":
                cur[pipe]["opening"] = float(t[3])
                cur[pipe]["tripped"] = flag(t[5])
            elif t[2] == "sent":
                cur[pipe]["sent"] = float(t[3])
            elif t[2] == "selected":
                cur[pipe]["selected"] = t[3]
        for pipe in order:
            rows.append(cur[pipe])

    def ctrl_out(fr, rows):
        for t in fr["lines"]:
            if t[0] != "ctrlOut":
                continue
            d = kv(t, 2)
            rows.append({"t": fr["t"], "pipe": t[1],
                         "measvar": float(d["measvar"]),
                         "pmcas": float(d["pmcas"]),
                         "setpvar": float(d["setpvar"]),
                         "errvar": float(d["errvar"]),
                         "intgvar": float(d["intgvar"]),
                         "saturated": flag(d["saturated"]),
                         "ratelimited": flag(d["ratelimited"]),
                         "activated": flag(d["activated"]),
                         "mode": float(d["mode"])})

    def valve_out(fr, rows):
        for t in fr["lines"]:
            if t[0] != "valveOut":
                continue
            d = kv(t, 2)
            rows.append({"t": fr["t"], "pipe": t[1], "kv": float(d["kv"]),
                         "gvalve": float(d["gvalve"]),
                         "valvdp": float(d["valvdp"]),
                         "uvalve": float(d["uvalve"]),
                         "pvalve": float(d["pvalve"]),
                         "arch": float(d["arch"])})

    def leak_out(fr, rows):
        for t in fr["lines"]:
            if t[0] != "leakOut":
                continue
            d = kv(t, 2)
            rows.append({"t": fr["t"], "pipe": t[1],
                         "lmlkg": float(d["lmlkg"]),
                         "gtleak": float(d["gtleak"]),
                         "qtleak": float(d["qtleak"]),
                         "ptleak": float(d["ptleak"]),
                         "wlleak": float(d["wlleak"])})

    def pump_out(fr, rows):
        for t in fr["lines"]:
            if t[0] != "pumpOut":
                continue
            d = kv(t, 2)
            rows.append({"t": fr["t"], "pipe": t[1],
                         "pumpspeed": float(d["pumpspeed"]),
                         "pumphead": float(d["pumphead"]),
                         "pumpdp": float(d["pumpdp"]),
                         "pumpqt": float(d["pumpqt"]),
                         "pumpgt": float(d["pumpgt"]),
                         "pumphp": float(d["pumphp"])})

    def well_out(fr, rows):
        for t in fr["lines"]:
            if t[0] != "wellOut":
                continue
            d = kv(t, 4)
            rows.append({"t": fr["t"], "name": t[1], "node": t[3],
                         "ptres": float(d["ptres"]),
                         "gtwell": float(d["gtwell"]),
                         "cggwell": float(d["cggwell"]),
                         "glwell": float(d["glwell"])})

    def node_out(fr, rows):
        for t in fr["lines"]:
            if t[0] != "nodeOut":
                continue
            d = kv(t, 4)
            rows.append({"t": fr["t"], "name": t[1], "node": t[3],
                         "ptbou": float(d["ptbou"]),
                         "gtbou": float(d["gtbou"]),
                         "ggbou": float(d["ggbou"]),
                         "glthlbou": float(d["glthlbou"]),
                         "dggdpb": float(d["dggdpb"]),
                         "dglthldpb": float(d["dglthldpb"]),
                         "dpbdgg": float(d["dpbdgg"]),
                         "dpbdglthl": float(d["dpbdglthl"])})

    def source_out(fr, rows):
        for t in fr["lines"]:
            if t[0] != "sourceOut":
                continue
            d = kv(t, 4)
            rows.append({"t": fr["t"], "src": t[1], "node": t[3],
                         "q": float(d["q"]),
                         "gtsour": float(d["gtsour"]),
                         "glsour": float(d["glsour"]),
                         "cggsour": float(d["cggsour"]),
                         "ptsour": float(d["ptsour"])})

    def net_control(fr, rows):
        for t in fr["lines"]:
            if t[0] != "netControl":
                continue
            d = kv(t, 2)
            rows.append({"t": float(d["t"]), "name": t[1],
                         "meas": float(d["meas"]),
                         "setpoint": float(d["setpoint"]),
                         "error": float(d["error"]),
                         "opening": float(d["opening"])})

    def pig_arrivals(fr, rows):
        for t in fr["lines"]:
            if t[0] != "pigEvent":
                continue
            d = kv(t, 3)
            rows.append({"t": float(d["t"]), "pipe": t[1],
                         "x": float(d["x"]), "v": float(d["v"]),
                         "front": float(d["front"]), "out": float(d["out"])})

    def shut_in(fr, rows):
        for t in fr["lines"]:
            if t[0] != "event":
                continue
            d = kv(t, 4)
            rows.append({"t": float(d["t"]), "kind": t[1], "name": t[2],
                         "phase": t[3], "value": float(d["value"])})

    for table, fn in [("nodes", nodes), ("pipes", pipes), ("volumes", volumes),
                      ("branches", branches), ("global", glob),
                      ("reservoir", reservoir),
                      ("reservoirDep", reservoir_dep),
                      ("station", station), ("stationMach", station_mach),
                      ("annulus", annulus), ("bop", bop), ("pig", pig),
                      ("pigOut", pig_out), ("tracerAge", tracer_age),
                      ("tracerOut", tracer_out), ("ctrl", ctrl),
                      ("ctrlOut", ctrl_out), ("valveOut", valve_out),
                      ("leakOut", leak_out), ("pumpOut", pump_out),
                      ("wellOut", well_out), ("nodeOut", node_out),
                      ("sourceOut", source_out),
                      ("netControl", net_control),
                      ("pigArrivals", pig_arrivals), ("shutIn", shut_in)]:
        for fr in frames:
            fn(fr, exp[table])
    return exp


# ---------------------------------------------------------------------------
# document vs printed rows
# ---------------------------------------------------------------------------
def table_rows_check(tag, name, table, want_rows):
    cols = [c["key"] for c in table.get("columns", [])]
    if cols != SCHEMA[name]:
        check(f"{tag}: {name} column schema", False,
              f"{cols} != {SCHEMA[name]}")
        return
    rows = table.get("rows")
    if not isinstance(rows, list) or len(rows) != len(want_rows):
        check(f"{tag}: {name} row count", False,
              f"{len(rows) if isinstance(rows, list) else rows} vs "
              f"{len(want_rows)}")
        return
    bad = None
    for i, (got, want) in enumerate(zip(rows, want_rows)):
        if set(got.keys()) != set(SCHEMA[name]):
            bad = f"row {i} keys {sorted(got.keys())}"
            break
        ok = True
        for k in SCHEMA[name]:
            g, w = got[k], want[k]
            if w is None:
                ok = ok and g is None
            elif isinstance(w, bool):
                ok = ok and (g is w)
            elif isinstance(w, str):
                ok = ok and (g == w)
            else:
                ok = ok and near(g, w)
            if not ok:
                bad = f"row {i} {k}: got {g!r} want {w!r}"
                break
        if not ok:
            break
    check(f"{tag}: {name} rows equal printed lines", bad is None,
          "" if bad is None else bad)


def table_envelope_check(tag, name, table, group):
    check(f"{tag}: {name} is a {group} table envelope",
          table.get("kind") == "chuanflow-results-table"
          and table.get("version") == 1
          and isinstance(table.get("columns"), list)
          and isinstance(table.get("rows"), list))
    keys = [c["key"] for c in table.get("columns", [])]
    units_ok = all(set(c.keys()) == {"key", "label", "unit"}
                   and isinstance(c["unit"], str)
                   for c in table.get("columns", []))
    check(f"{tag}: {name} columns carry key/label/unit",
          keys == SCHEMA[name] and units_ok, f"{keys}")


def run_arm(tag, case, expect_optional, expect_events=(), meta_expect=None):
    """Three-run arm: without block, with block, with block again."""
    base = read_case(case)
    d = tempfile.mkdtemp(prefix="cf732_" + case + "_")
    try:
        rc0, out0, plain_dir = run_text(base, "plain")
        check(f"{tag}: plain run rc 0", rc0 == 0, f"rc={rc0}")
        check(f"{tag}: plain run writes no json beside the case",
              not any(f.endswith(".json") for f in os.listdir(plain_dir)))
        shutil.rmtree(plain_dir, ignore_errors=True)

        jp1 = os.path.join(d, "r1.json")
        rc1, out1, run1_dir = run_text(with_output(base, jp1), "with1")
        shutil.rmtree(run1_dir, ignore_errors=True)
        check(f"{tag}: json run rc 0", rc1 == 0, f"rc={rc1}")
        check(f"{tag}: stdout byte-identical with json block", out1 == out0)
        check(f"{tag}: json file written", os.path.exists(jp1))

        jp2 = os.path.join(d, "r2.json")
        rc2, out2, run2_dir = run_text(with_output(base, jp2), "with2")
        shutil.rmtree(run2_dir, ignore_errors=True)
        check(f"{tag}: second json run rc 0", rc2 == 0, f"rc={rc2}")
        with open(jp1, "rb") as f1, open(jp2, "rb") as f2:
            check(f"{tag}: two json runs byte-identical",
                  f1.read() == f2.read())

        doc, raw = load_json_strict(jp1)
        check(f"{tag}: document keys",
              list(doc.keys())[:4] == ["kind", "version", "meta", "status"],
              str(list(doc.keys())))
        check(f"{tag}: kind/version",
              doc.get("kind") == "chuanflow-transient-result"
              and doc.get("version") == 1)

        frames, solved = parse_frames(out1)
        exp_rows = build_expected(frames)

        meta = doc["meta"]
        check(f"{tag}: meta kernel/SI",
              meta.get("kernel") == "chflow-1d-transient"
              and meta.get("unitSystem") == "SI")
        status = doc["status"]
        check(f"{tag}: status.frame count equals reported frames",
              status.get("frames") == len(frames),
              f"{status.get('frames')} vs {len(frames)}")
        check(f"{tag}: status.steps equals printed solved line",
              solved is not None and status.get("steps") == solved,
              f"{status.get('steps')} vs {solved}")
        check(f"{tag}: status.completed true",
              status.get("completed") is True)
        check(f"{tag}: status.finalTime equals last reported frame",
              near(status.get("finalTime"), frames[-1]["t"], 1e-12, 1e-15),
              f"{status.get('finalTime')} vs {frames[-1]['t']}")

        if meta_expect:
            for k, v in meta_expect.items():
                check(f"{tag}: meta.{k} == {v}", meta.get(k) == v,
                      f"got {meta.get(k)!r}")

        series = doc["series"]
        events = doc.get("events", {})
        check(f"{tag}: events key present iff a journal recorded something",
              (not expect_events) == ("events" not in doc))

        check(f"{tag}: always-present core series",
              all(n in series for n in CORE))
        for name in CORE:
            table_envelope_check(tag, name, series[name], "series")
            table_rows_check(tag, name, series[name], exp_rows[name])

        # optional series: exactly the families with printed rows
        printed_optional = [n for n in SCHEMA
                            if n not in CORE and n not in EVENTS
                            and len(exp_rows[n]) > 0]
        check(f"{tag}: optional series == printed families",
              sorted(k for k in series if k not in CORE)
              == sorted(printed_optional),
              f"{sorted(k for k in series if k not in CORE)} vs "
              f"{sorted(printed_optional)}")
        check(f"{tag}: declared optional expectation",
              sorted(printed_optional) == sorted(expect_optional),
              f"{sorted(printed_optional)} vs {sorted(expect_optional)}")
        for name in printed_optional:
            table_envelope_check(tag, name, series[name], "series")
            table_rows_check(tag, name, series[name], exp_rows[name])

        printed_events = [n for n in EVENTS if len(exp_rows[n]) > 0]
        check(f"{tag}: event tables == printed journals",
              sorted(events.keys()) == sorted(printed_events)
              and sorted(printed_events) == sorted(expect_events),
              f"{sorted(events.keys())} / {sorted(printed_events)}")
        for name in printed_events:
            table_envelope_check(tag, name, events[name], "events")
            table_rows_check(tag, name, events[name], exp_rows[name])
    finally:
        shutil.rmtree(d, ignore_errors=True)


def contract_checks():
    base = read_case("transientBlowdown")
    d = tempfile.mkdtemp(prefix="cf732_contract_")
    try:
        rc, out, rd = run_text(base, "plain")
        check("contract: plain run writes no json file",
              rc == 0 and not any(f.endswith(".json")
                                  for f in os.listdir(rd)))
        shutil.rmtree(rd, ignore_errors=True)
        rc, out, rd = run_text(base + "\noutput { }\n", "empty")
        check("contract: empty output block runs and writes no json",
              rc == 0 and not any(f.endswith(".json")
                                  for f in os.listdir(rd)))
        shutil.rmtree(rd, ignore_errors=True)
        rc, out, rd = run_text(
            base + "\noutput { vtk \"x.vtk\"; }\n", "badkey")
        check("contract: unknown output key refused loud",
              rc != 0 and "unknown key" in out, f"rc={rc} out={out[-120:]}")
        shutil.rmtree(rd, ignore_errors=True)

        missing = os.path.join(d, "no_such_dir", "out.json")
        rc, out, rd = run_text(
            base + f'\noutput {{ json "{missing}"; }}\n', "badpath")
        check("contract: unopenable path refused loud",
              rc != 0 and "1d result json: cannot open" in out,
              f"rc={rc} out={out[-160:]}")
        shutil.rmtree(rd, ignore_errors=True)

        loop = read_case("transientLoopDyn")
        jp_loop = os.path.join(d, "loop.json")
        rc, out, rd = run_text(
            loop + f'\noutput {{ json "{jp_loop}"; }}\n', "loop")
        check("contract: loopDyn refuses json output loud",
              rc != 0 and "output json is not supported" in out
              and not os.path.exists(jp_loop), f"rc={rc} out={out[-160:]}")
        shutil.rmtree(rd, ignore_errors=True)
    finally:
        shutil.rmtree(d, ignore_errors=True)


def main():
    if not os.path.exists(EXE):
        print("missing executable: " + EXE)
        sys.exit(2)

    run_arm("A blowdown", "transientBlowdown", [],
            meta_expect={"nodes": 2, "pipes": 1, "dt": 0.05, "endTime": 5,
                         "startTime": 0, "reportEvery": 1,
                         "adaptive": False, "energy": False})
    run_arm("B adaptive", "transientAdaptiveCfl", [],
            meta_expect={"adaptive": True, "energy": False})
    run_arm("C energy/tracer/leak", "transientResultJson",
            ["tracerAge", "tracerOut", "leakOut"],
            meta_expect={"energy": True, "reportEvery": 5})
    run_arm("D1 wellCoup", "transientWellCoup",
            ["reservoir", "reservoirDep", "station", "pumpOut", "wellOut",
             "nodeOut"])
    run_arm("D2 stationMach", "transientStationMach", ["stationMach"])
    run_arm("D3 wellControlDistributed", "transientWellControlDistributed",
            ["annulus", "bop", "valveOut"])
    run_arm("D4 pigging", "transientNetworkPigging", ["pig", "pigOut"],
            expect_events=["pigArrivals"])
    run_arm("D5 endController", "transientEndController",
            ["ctrl", "ctrlOut", "sourceOut"])
    run_arm("D6 wellboreEquipment", "transientWellboreEquipment",
            ["pumpOut", "sourceOut"])
    run_arm("D7 shutInAlias", "transientShutInAlias", ["valveOut"],
            expect_events=["shutIn"])
    run_arm("D8 netControl", "transientNetControl",
            ["sourceOut", "netControl"])
    run_arm("D9 betaMomentum", "transientBetaMomentum", [])
    run_arm("D10 yieldStaticHold", "transientYieldStaticHold", [])
    contract_checks()

    print("\n%d checks, %d failed" % (accepted + len(fails), len(fails)))
    if fails:
        print("FAILED: " + ", ".join(fails))
        sys.exit(1)


if __name__ == "__main__":
    main()
