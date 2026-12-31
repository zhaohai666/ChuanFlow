#!/usr/bin/env python3
"""5.733 (TFJSON) -- two-fluid structured result document checker.

`output { json <path>; }` in chflow-1d-twofluid writes one JSON document
(kind chuanflow-twofluid-result) built from the same readout accessors the
per-frame stdout lines print from. For every arm the checker runs the case
without the block, with the block (holding the document against the printed
text) and twice with the block (byte-determinism), and checks the contract:

  A. envelope: kind chuanflow-twofluid-result, version 1, meta (kernel
     chflow-1d-twofluid, unitSystem SI, mode network|serial, pipes,
     sections, junctions, dt, endTime, reportEvery, adaptive), status
     (frames == printed frame headers, steps == the printed
     `twoFluid [network] solved: steps=` line, finalTime == last frame
     clock, completed true).

  B. always-present series: every printed frame header, junction / pipe /
     pnode / pcell (network) or node / cell (serial) line is one row, and
     every column equals the printed token of that line; a gated column
     the line did not print is JSON null. The 69-column cell row covers
     the whole gated vocabulary (zone, pA/pT/rhoA/aA, slip, p/h/wax/...,
     frz, dEff/blk/phi, asph/scale/scaleIntensity/rate, entr/inh/Teq/dTsub,
     muEff/tauY/tauE/solid, sand/bed, wallT, uG/uL, kdtsub/hdep,
     wdep/wdrv/wT, sdep/somg/sp, vcrit, wA/vW/vO/wS, vwm/wdp/wfw/wvl,
     aO/aW/aG, susp/sandbed, aPh/Tl/Tg/Tm/qpc/gam).

  C. companion series: cellComposition / pcellComposition (comp, the
     three-phase bO..bcl block, z*, real-gas rG/rL/y*, gasComposition gY*),
     cellBlackOil / pcellBlackOil (bo rs rL rG muL muG), cellTabPvt
     (aPvt mG pPvt rGt rLt muLt muGt, only for tabulated sections) each
     equal the gated block printed on the cell/pcell line.

  D. optional readout families (one arm per family, each arm asserts the
     exact family set it prints): staticHold, waterMom, gasLift, plug,
     zoneTracking, zoneTrackingZone, threePhase, plugTravel, plugLump,
     stratified, htcMap, satFlash, fcp, aunode, face, fcpface, face3,
     sandclamp, titration, slugstat, sandprod, sandprodP, riskErosion,
     riskHydrate, riskCorrosion, slugCount, slugbody, slugtrackCount,
     slugtrack, slugStats, slugcap, slugcapStats, purge, pig, terrainCount,
     terrainDip, terrainDeposits, terrainSlug, thermal, phaseThermal,
     formation, formationE1, form. The event journals slugtrackEvent,
     slugcapEvent, purgeEvent, pigArrivals equal the printed journal lines
     (event clock t, null out/duration/cycle/period unless the kind carries
     them) and the `events` object is present iff a journal printed.

  E. contract: stdout byte-identical with and without the block; two runs
     write byte-identical JSON; absent block writes no file; an empty
     output block writes no file; an unknown key in output{} is refused
     loud; an unopenable path is refused loud; strict JSON (no NaN/Infinity
     tokens; non-finite -> null); uniform table envelope (kind
     chuanflow-results-table, version 1, columns key/label/unit, row key
     set == column key set).

Usage: python3 tests/check_two_fluid_result_json.py [exe]
"""
import json
import math
import os
import shutil
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
DEFAULT_EXE = "/Users/haizai/project/ChuanFlow/build/src/1d/apps/chflow-1d-twofluid"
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
        return got is None and want is None
    return abs(got - want) <= rtol * max(abs(want), 1.0) + atol


def run_text(text, tag="case", cwd=None):
    d = tempfile.mkdtemp(prefix="cf733_")
    path = os.path.join(d, tag + ".dict")
    with open(path, "w", encoding="utf-8") as f:
        f.write(text)
    p = subprocess.run([EXE, path], capture_output=True, text=True,
                       cwd=cwd or d)
    return p.returncode, (p.stdout or "") + (p.stderr or ""), d


def read_case(rel):
    """Read a deck relative to tests/cases; run it in its own directory so
    relative sibling references (pvt / fluid-zone files) resolve."""
    path = os.path.join(CASES, rel)
    with open(path, encoding="utf-8") as f:
        return f.read(), os.path.dirname(path)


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
    """Split the two-fluid trace into reported frames and the solved line.

    A frame header is `[chflow] t <time> net` (network) or
    `[chflow] t <time> vm <vm> dp <dp>` (serial); every readout line of the
    frame follows it until the next header or the solved line.
    """
    frames = []
    cur = None
    solved = None
    for raw in out.splitlines():
        if not raw.startswith("[chflow]"):
            continue
        t = raw[len("[chflow]"):].split()
        if not t:
            continue
        if t[0] == "t" and len(t) >= 3 and t[2] in ("net", "vm"):
            if t[2] == "net":
                cur = {"t": float(t[1]), "vm": None, "dp": None,
                       "net": True, "lines": []}
            else:
                cur = {"t": float(t[1]), "vm": float(t[3]),
                       "dp": float(t[5]), "net": False, "lines": []}
            frames.append(cur)
        elif t[0] == "twoFluid":
            try:
                i = t.index("solved:")
            except ValueError:
                continue
            tok = t[i + 1]
            solved = int(tok.split("=")[1]) if "=" in tok else int(tok)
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


def numv(s):
    v = float(s)
    return v if math.isfinite(v) else None


def numdict(d):
    return {k: numv(v) for k, v in d.items()}


# ---------------------------------------------------------------------------
# pinned schema: table name -> ordered column keys
# ---------------------------------------------------------------------------
SCHEMA = {
    "frames": ["t", "vm", "dp"],
    "junction": ["t", "junction", "p", "net"],
    "pipe": ["t", "pipe", "vm", "dp"],
    "pnode": ["t", "pipe", "index", "p"],
    "pcell": ["t", "pipe", "cell", "alpha", "water", "vsl", "vsg", "T",
              "htc", "p", "h", "wax", "waxSat", "dEff", "asph", "scale",
              "scaleSI", "scaleRate", "entr", "inh", "Teq", "dTsub"],
    "node": ["t", "node", "p"],
    "cell": ["t", "cell", "alpha", "water", "vsl", "vsg", "T", "htc",
             "slip", "zone", "pA", "pT", "rhoA", "aA", "p", "h", "wax",
             "waxSat", "frz", "frzSat", "frzSup", "dEff", "blk", "phi",
             "asph", "scale", "scaleSI", "scaleRate", "entr", "inh", "Teq",
             "dTsub", "muEff", "tauY", "tauE", "solid", "sand", "bed",
             "wallT", "uG", "uL", "kdtsub", "hdep", "wdep", "wdrv", "wT",
             "sdep", "somg", "sp", "vcrit", "wA", "vW", "vO", "wS", "vwm",
             "wdp", "wfw", "wvl", "aO", "aW", "aG", "susp", "sandbed",
             "aPh", "Tl", "Tg", "Tm", "qpc", "gam"],
    "staticHold": ["t", "pipe", "hold"],
    "waterMom": ["t", "vmOld", "vmNew"],
    "gasLift": ["t", "cell", "pt", "pc", "pvo", "pvc", "mdot", "cum",
                "open", "choked"],
    "plug": ["t", "max", "mean", "tau", "budget", "failing"],
    "zoneTracking": ["t", "mixMean", "mixMax", "liqInv", "gasInv"],
    "zoneTrackingZone": ["t", "zone", "liq", "gas", "front"],
    "threePhase": ["t", "aqueous", "max", "waterMax", "balance"],
    "plugTravel": ["t", "count", "moving"],
    "plugLump": ["t", "lump", "front", "vol", "dp", "mob", "mobile", "u",
                 "g", "d", "gsum", "dsum", "from"],
    "stratified": ["t", "live", "sections", "us", "dpdz"],
    "htcMap": ["t", "cell", "regime", "pattern"],
    "satFlash": ["t", "cell", "bubble", "dew"],
    "fcp": ["t", "cell", "alpha", "m", "T", "uG", "uL"],
    "aunode": ["t", "face", "u"],
    "face": ["t", "face", "F", "G"],
    "fcpface": ["t", "face", "F", "G", "vm"],
    "face3": ["t", "face", "Fo", "Fw", "Fg", "vm"],
    "sandclamp": ["t", "vol"],
    "titration": ["t", "V", "w"],
    "slugstat": ["t", "count", "first", "last", "period", "length", "freq"],
    "sandprod": ["t", "rate", "maxSeg", "cum"],
    "sandprodP": ["t", "cell", "p"],
    "riskErosion": ["t", "seg", "vm", "rhom", "velim", "ratio", "over",
                    "exceeded"],
    "riskHydrate": ["t", "seg", "p", "T", "Teq", "dTsub", "grade"],
    "riskCorrosion": ["t", "co2", "h2s", "band", "sour"],
    "slugCount": ["t", "count"],
    "slugbody": ["t", "slug", "rear", "front", "length", "inv"],
    "slugtrackCount": ["t", "count"],
    "slugtrack": ["t", "id", "xR", "xF", "L", "inv", "uF", "uR"],
    "slugStats": ["t", "gen", "merge", "out", "meanVolume", "meanLength",
                  "freq"],
    "slugcap": ["t", "id", "xR", "xF", "L", "inv", "holdup", "uF", "uR",
                "cap", "shed"],
    "slugcapStats": ["t", "live", "init", "merge", "dissolve", "out",
                     "meanLength", "meanVolume", "meanHoldup", "meanSpeed",
                     "cap", "shed", "freq", "outVol"],
    "purge": ["t", "phase", "x_wave", "u_wave", "cap", "pbase", "head",
              "cycles", "out"],
    "pig": ["t", "x", "v", "holdupFront", "outVol", "arrived"],
    "terrainCount": ["t", "count"],
    "terrainDip": ["t", "dip", "s", "depth", "len", "inv", "cap", "fill",
                   "head", "slugReady"],
    "terrainDeposits": ["t", "deposits"],
    "thermal": ["t", "qWall", "qInlet"],
    "phaseThermal": ["t", "qPhase"],
    "formation": ["t", "qFar", "qIntake", "qStore", "farRise"],
    "formationE1": ["t", "e0p1", "e1", "e10", "e50"],
    "form": ["t", "cell", "layer", "value"],
    # events group
    "slugtrackEvent": ["t", "id", "xR", "xF", "L", "inv", "uF", "uR",
                       "event", "out", "duration"],
    "slugcapEvent": ["t", "id", "xR", "xF", "L", "inv", "holdup", "uF",
                     "uR", "cap", "shed", "event", "out", "duration"],
    "purgeEvent": ["t", "x_wave", "head", "cap", "phase", "cycle", "out",
                   "duration", "period"],
    "pigArrivals": ["t", "x", "v", "holdupFront", "outVol"],
}
CORE_NET = ["frames", "junction", "pipe", "pnode", "pcell"]
CORE_SER = ["frames", "node", "cell"]
EVENTS = {"slugtrackEvent", "slugcapEvent", "purgeEvent", "pigArrivals"}
# tables whose column set depends on the deck (component count / gated
# blocks); the arm pins the exact expected column list
DYNAMIC = {"cellComposition", "cellBlackOil", "cellTabPvt",
           "pcellComposition", "pcellBlackOil", "terrainSlug"}


# ---------------------------------------------------------------------------
# expected rows straight from the printed tokens
# ---------------------------------------------------------------------------
def build_expected(frames):
    """Return {table: [row dict]} built from the printed token lines.

    Rows are appended in the printed order (which is the order the app
    records them in), so per-table frame and entity order matches too.
    """
    exp = {name: [] for name in list(SCHEMA) + sorted(DYNAMIC)}

    def add(name, row):
        exp[name].append(row)

    for fr in frames:
        t0 = fr["t"]
        if fr["net"]:
            add("frames", {"t": t0, "vm": None, "dp": None})
        else:
            add("frames", {"t": t0, "vm": fr["vm"], "dp": fr["dp"]})

        for t in fr["lines"]:
            k = t[0]

            # ---- network readout -------------------------------------
            if k == "junction" and len(t) >= 6:
                d = kv(t, 2)
                add("junction", {"t": t0, "junction": t[1],
                                 "p": numv(d["p"]), "net": numv(d["net"])})
            elif k == "pipe" and len(t) >= 6:
                d = kv(t, 2)
                add("pipe", {"t": t0, "pipe": t[1], "vm": numv(d["vm"]),
                             "dp": numv(d["dp"])})
            elif k == "static" and len(t) >= 3 and t[1] == "hold":
                if len(t) == 4:  # network: static hold <pipe> <0|1>
                    add("staticHold", {"t": t0, "pipe": t[2],
                                       "hold": flag(t[3])})
                else:  # serial: static hold <0|1>
                    add("staticHold", {"t": t0, "pipe": None,
                                       "hold": flag(t[2])})
            elif k == "pnode" and len(t) >= 5:
                d = kv(t, 3)
                add("pnode", {"t": t0, "pipe": t[1],
                              "index": numv(t[2]), "p": numv(d["p"])})
            elif k == "pcell" and len(t) >= 10:
                pipe = t[1]
                cell = numv(t[2])
                blocks = cell_blocks(t[3:])
                main = {"t": t0, "pipe": pipe, "cell": cell,
                        **numdict(blocks["cell"])}
                add("pcell", main)
                if blocks["comp"]:
                    add("pcellComposition",
                        {"t": t0, "pipe": pipe, "cell": cell,
                         **numdict(blocks["comp"])})
                if blocks["bo"]:
                    add("pcellBlackOil",
                        {"t": t0, "pipe": pipe, "cell": cell,
                         **numdict(blocks["bo"])})

            # ---- serial readout --------------------------------------
            elif k == "waterMom" and len(t) >= 5:
                d = kv(t, 1)
                add("waterMom", {"t": t0, "vmOld": numv(d["vmOld"]),
                                 "vmNew": numv(d["vmNew"])})
            elif k == "gasLift" and len(t) >= 18 and t[1] == "cell":
                d = kv(t, 3)
                add("gasLift", {"t": t0, "cell": numv(t[2]),
                                "pt": numv(d["pt"]), "pc": numv(d["pc"]),
                                "pvo": numv(d["pvo"]),
                                "pvc": numv(d["pvc"]),
                                "mdot": numv(d["mdot"]),
                                "cum": numv(d["cum"]),
                                "open": flag(d["open"]),
                                "choked": flag(d["choked"])})
            elif k == "plug" and len(t) >= 3 and t[1] == "max":
                d = kv(t, 1)
                add("plug", {"t": t0, "max": numv(d["max"]),
                             "mean": numv(d["mean"]),
                             "tau": numv(d["tau"]),
                             "budget": numv(d["budget"]),
                             "failing": numv(d["failing"])})
            elif k == "zoneTracking" and len(t) >= 3 and t[1] == "mixMean":
                d = kv(t, 1)
                add("zoneTracking",
                    {"t": t0, "mixMean": numv(d["mixMean"]),
                     "mixMax": numv(d["mixMax"]),
                     "liqInv": numv(d["liqInv"]),
                     "gasInv": numv(d["gasInv"])})
            elif k == "zoneTracking" and len(t) >= 9 and t[1] == "zone":
                d = kv(t, 3)
                add("zoneTrackingZone",
                    {"t": t0, "zone": numv(t[2]),
                     "liq": numv(d["liq"]), "gas": numv(d["gas"]),
                     "front": numv(d["front"])})
            elif k == "threePhase" and len(t) >= 9:
                d = kv(t, 1)
                add("threePhase",
                    {"t": t0, "aqueous": numv(d["aqueous"]),
                     "max": numv(d["max"]),
                     "waterMax": numv(d["waterMax"]),
                     "balance": numv(d["balance"])})
            elif k == "plug" and len(t) >= 5 and t[1] == "travel":
                d = kv(t, 3)
                add("plugTravel", {"t": t0, "count": numv(t[2]),
                                   "moving": numv(d["moving"])})
            elif k == "plug" and len(t) >= 10 and t[1] == "lump":
                lump = numv(t[2])
                d = {}
                marker = None
                i = 3
                while i + 1 < len(t):
                    if t[i] in ("MOBILE", "STALLED"):
                        marker = t[i]
                        i += 1
                        continue
                    d[t[i]] = t[i + 1]
                    i += 2
                add("plugLump",
                    {"t": t0, "lump": lump, "front": numv(d["front"]),
                     "vol": numv(d["vol"]), "dp": numv(d["dp"]),
                     "mob": numv(d["mob"]),
                     "mobile": marker == "MOBILE",
                     "u": numv(d["u"]), "g": numv(d["g"]),
                     "d": numv(d["d"]), "gsum": numv(d["gsum"]),
                     "dsum": numv(d["dsum"]), "from": numv(d["from"])})
            elif k == "stratified" and len(t) >= 9 \
                    and t[1] == "sections":
                d = kv(t, 3)
                add("stratified",
                    {"t": t0, "live": numv(t[2]), "sections": numv(d["of"]),
                     "us": numv(d["us"]), "dpdz": numv(d["dpdz"])})
            elif k == "node" and len(t) >= 4:
                d = kv(t, 2)
                add("node", {"t": t0, "node": numv(t[1]),
                             "p": numv(d["p"])})
            elif k == "cell" and len(t) >= 10:
                cell = numv(t[1])
                blocks = cell_blocks(t[2:])
                add("cell", {"t": t0, "cell": cell,
                             **numdict(blocks["cell"])})
                if blocks["comp"]:
                    add("cellComposition",
                        {"t": t0, "cell": cell,
                         **numdict(blocks["comp"])})
                if blocks["bo"]:
                    add("cellBlackOil",
                        {"t": t0, "cell": cell,
                         **numdict(blocks["bo"])})
                if blocks["tab"]:
                    add("cellTabPvt",
                        {"t": t0, "cell": cell,
                         **numdict(blocks["tab"])})
            elif k == "htcMap" and len(t) >= 6:
                d = kv(t, 2)
                add("htcMap", {"t": t0, "cell": numv(t[1]),
                               "regime": numv(d["regime"]),
                               "pattern": numv(d["pattern"])})
            elif k == "satFlash" and len(t) >= 6:
                d = kv(t, 2)
                add("satFlash", {"t": t0, "cell": numv(t[1]),
                                 "bubble": numv(d["bubble"]),
                                 "dew": numv(d["dew"])})
            elif k == "fcp" and len(t) >= 12:
                d = kv(t, 2)
                add("fcp", {"t": t0, "cell": numv(t[1]),
                            "alpha": numv(d["alpha"]), "m": numv(d["m"]),
                            "T": numv(d["T"]), "uG": numv(d["uG"]),
                            "uL": numv(d["uL"])})
            elif k == "aunode" and len(t) >= 4:
                d = kv(t, 2)
                add("aunode", {"t": t0, "face": numv(t[1]),
                               "u": numv(d["u"])})
            elif k == "face" and len(t) >= 6:
                d = kv(t, 2)
                add("face", {"t": t0, "face": numv(t[1]),
                             "F": numv(d["F"]), "G": numv(d["G"])})
            elif k == "fcpface" and len(t) >= 8:
                d = kv(t, 2)
                add("fcpface", {"t": t0, "face": numv(t[1]),
                                "F": numv(d["F"]), "G": numv(d["G"]),
                                "vm": numv(d["vm"])})
            elif k == "face3" and len(t) >= 10:
                d = kv(t, 2)
                add("face3", {"t": t0, "face": numv(t[1]),
                              "Fo": numv(d["Fo"]), "Fw": numv(d["Fw"]),
                              "Fg": numv(d["Fg"]), "vm": numv(d["vm"])})
            elif k == "sandclamp" and len(t) >= 3:
                d = kv(t, 1)
                add("sandclamp", {"t": t0, "vol": numv(d["vol"])})
            elif k == "titration" and len(t) >= 5:
                d = kv(t, 1)
                add("titration", {"t": t0, "V": numv(d["V"]),
                                  "w": numv(d["w"])})
            elif k == "slugstat" and len(t) >= 13:
                d = kv(t, 1)
                add("slugstat",
                    {"t": t0, "count": numv(d["count"]),
                     "first": numv(d["first"]), "last": numv(d["last"]),
                     "period": numv(d["period"]),
                     "length": numv(d["length"]),
                     "freq": numv(d["freq"])})
            elif k == "sandprod" and len(t) >= 10 and t[1] == "t":
                d = {}
                pressures = []
                i = 3
                while i < len(t):
                    if t[i] == "p":
                        pressures = [numv(x) for x in t[i + 1:]]
                        break
                    d[t[i]] = t[i + 1]
                    i += 2
                add("sandprod", {"t": t0, "rate": numv(d["rate"]),
                                 "maxSeg": numv(d["maxSeg"]),
                                 "cum": numv(d["cum"])})
                for ci, pv in enumerate(pressures):
                    add("sandprodP", {"t": t0, "cell": float(ci),
                                      "p": pv})
            elif k == "risk" and len(t) >= 10 and t[1] == "erosion":
                d = kv(t, 4)
                add("riskErosion",
                    {"t": t0, "seg": numv(t[3]), "vm": numv(d["vm"]),
                     "rhom": numv(d["rhom"]),
                     "velim": numv(d["velim"]),
                     "ratio": numv(d["ratio"]),
                     "over": numv(d["over"]),
                     "exceeded": t[-1] == "OVER"})
            elif k == "risk" and len(t) >= 12 and t[1] == "hydrate":
                d = kv(t, 4)
                add("riskHydrate",
                    {"t": t0, "seg": numv(t[3]), "p": numv(d["p"]),
                     "T": numv(d["T"]), "Teq": numv(d["Teq"]),
                     "dTsub": numv(d["dTsub"]),
                     "grade": numv(d["grade"])})
            elif k == "risk" and len(t) >= 8 and t[1] == "corrosion":
                d = kv(t, 2)
                add("riskCorrosion",
                    {"t": t0, "co2": numv(d["co2"]),
                     "h2s": numv(d["h2s"]), "band": numv(d["band"]),
                     "sour": flag(d["sour"])})
            elif k == "slug" and len(t) >= 3 and t[1] == "count":
                add("slugCount", {"t": t0, "count": numv(t[2])})
            elif k == "slugbody" and len(t) >= 10:
                d = kv(t, 2)
                add("slugbody",
                    {"t": t0, "slug": numv(t[1]),
                     "rear": numv(d["rear"]), "front": numv(d["front"]),
                     "length": numv(d["length"]),
                     "inv": numv(d["inv"])})
            elif k == "slugtrack" and len(t) >= 3 and t[1] == "count":
                add("slugtrackCount", {"t": t0, "count": numv(t[2])})
            elif k == "slugtrack" and len(t) >= 16:
                d = kv(t, 2)
                ev = d["event"]
                if ev == "NONE":
                    add("slugtrack",
                        {"t": t0, "id": numv(t[1]),
                         "xR": numv(d["xR"]), "xF": numv(d["xF"]),
                         "L": numv(d["L"]), "inv": numv(d["inv"]),
                         "uF": numv(d["uF"]), "uR": numv(d["uR"])})
                else:
                    add("slugtrackEvent",
                        {"t": numv(d["t"]), "id": numv(t[1]),
                         "xR": numv(d["xR"]), "xF": numv(d["xF"]),
                         "L": numv(d["L"]), "inv": numv(d["inv"]),
                         "uF": numv(d["uF"]), "uR": numv(d["uR"]),
                         "event": ev,
                         "out": numv(d["out"]) if "out" in d else None,
                         "duration": (numv(d["duration"])
                                      if "duration" in d else None)})
            elif k == "slugStats" and len(t) >= 14:
                d = kv(t, 1)
                add("slugStats",
                    {"t": t0, "gen": numv(d["gen"]),
                     "merge": numv(d["merge"]), "out": numv(d["out"]),
                     "meanVolume": numv(d["meanVolume"]),
                     "meanLength": numv(d["meanLength"]),
                     "freq": numv(d["freq"])})
            elif k == "slugcap" and len(t) >= 24:
                d = kv(t, 2)
                ev = d["event"]
                if ev == "NONE":
                    add("slugcap",
                        {"t": t0, "id": numv(t[1]),
                         "xR": numv(d["xR"]), "xF": numv(d["xF"]),
                         "L": numv(d["L"]), "inv": numv(d["inv"]),
                         "holdup": numv(d["holdup"]),
                         "uF": numv(d["uF"]), "uR": numv(d["uR"]),
                         "cap": numv(d["cap"]), "shed": numv(d["shed"])})
                else:
                    add("slugcapEvent",
                        {"t": numv(d["t"]), "id": numv(t[1]),
                         "xR": numv(d["xR"]), "xF": numv(d["xF"]),
                         "L": numv(d["L"]), "inv": numv(d["inv"]),
                         "holdup": numv(d["holdup"]),
                         "uF": numv(d["uF"]), "uR": numv(d["uR"]),
                         "cap": numv(d["cap"]), "shed": numv(d["shed"]),
                         "event": ev,
                         "out": numv(d["out"]) if "out" in d else None,
                         "duration": (numv(d["duration"])
                                      if "duration" in d else None)})
            elif k == "slugcapStats" and len(t) >= 28:
                d = kv(t, 1)
                add("slugcapStats",
                    {"t": t0, "live": numv(d["live"]),
                     "init": numv(d["init"]),
                     "merge": numv(d["merge"]),
                     "dissolve": numv(d["dissolve"]),
                     "out": numv(d["out"]),
                     "meanLength": numv(d["meanLength"]),
                     "meanVolume": numv(d["meanVolume"]),
                     "meanHoldup": numv(d["meanHoldup"]),
                     "meanSpeed": numv(d["meanSpeed"]),
                     "cap": numv(d["cap"]), "shed": numv(d["shed"]),
                     "freq": numv(d["freq"]),
                     "outVol": numv(d["outVol"])})
            elif k == "purge" and len(t) >= 11:
                d = kv(t, 1)
                if "u_wave" in d:
                    add("purge",
                        {"t": t0, "phase": d["phase"],
                         "x_wave": numv(d["x_wave"]),
                         "u_wave": numv(d["u_wave"]),
                         "cap": numv(d["cap"]),
                         "pbase": numv(d["pbase"]),
                         "head": numv(d["head"]),
                         "cycles": numv(d["cycles"]),
                         "out": numv(d["out"])})
                else:
                    add("purgeEvent",
                        {"t": numv(d["t"]),
                         "x_wave": numv(d["x_wave"]),
                         "head": numv(d["head"]),
                         "cap": numv(d["cap"]), "phase": d["phase"],
                         "cycle": (numv(d["cycle"])
                                   if "cycle" in d else None),
                         "out": numv(d["out"]) if "out" in d else None,
                         "duration": (numv(d["duration"])
                                      if "duration" in d else None),
                         "period": (numv(d["period"])
                                    if "period" in d else None)})
            elif k == "pig" and len(t) >= 12:
                d = kv(t, 1)
                if d["event"] == "ARRIVE":
                    add("pigArrivals",
                        {"t": numv(d["t"]), "x": numv(d["x"]),
                         "v": numv(d["v"]),
                         "holdupFront": numv(d["holdupFront"]),
                         "outVol": numv(d["outVol"])})
                else:
                    add("pig",
                        {"t": t0, "x": numv(d["x"]), "v": numv(d["v"]),
                         "holdupFront": numv(d["holdupFront"]),
                         "outVol": numv(d["outVol"]),
                         "arrived": d["event"] == "NONE"})
            elif k == "terrain" and len(t) >= 3 and t[1] == "count":
                add("terrainCount", {"t": t0, "count": numv(t[2])})
            elif k == "terrain" and len(t) >= 18 and t[1] == "dip":
                d = kv(t, 3)
                add("terrainDip",
                    {"t": t0, "dip": numv(t[2]), "s": numv(d["s"]),
                     "depth": numv(d["depth"]), "len": numv(d["len"]),
                     "inv": numv(d["inv"]), "cap": numv(d["cap"]),
                     "fill": numv(d["fill"]), "head": numv(d["head"]),
                     "slugReady": t[-1] == "SLUG-READY"})
            elif k == "terrain" and len(t) >= 3 and t[1] == "deposits":
                add("terrainDeposits", {"t": t0, "deposits": numv(t[2])})
            elif k == "terrain" and len(t) >= 10 and t[1] == "slug":
                d = kv(t, 3)
                marker = t[-1]
                add("terrainSlug",
                    {"t": t0, "slug": numv(t[2]), "front": numv(d["front"]),
                     "vol": numv(d["vol"]),
                     "from": numv(d["from"]),
                     **{kk: numv(vv) for kk, vv in d.items()
                        if kk in ("us", "pcap", "cfront", "c0uM", "uj",
                                  "xv", "pick", "dep", "af", "uf", "psum",
                                  "dsum")},
                     "active": marker == "ACTIVE"})
            elif k == "thermal:" and len(t) >= 5:
                d = kv(t, 1)
                add("thermal", {"t": t0, "qWall": numv(d["qWall"]),
                                "qInlet": numv(d["qInlet"])})
            elif k == "phaseThermal:" and len(t) >= 3:
                d = kv(t, 1)
                add("phaseThermal", {"t": t0,
                                     "qPhase": numv(d["qPhase"])})
            elif k == "formation:" and len(t) >= 9:
                d = kv(t, 1)
                add("formation",
                    {"t": t0, "qFar": numv(d["qFar"]),
                     "qIntake": numv(d["qIntake"]),
                     "qStore": numv(d["qStore"]),
                     "farRise": numv(d["farRise"])})
            elif k == "formation" and len(t) >= 10 and t[1] == "e1:":
                vals = t[3::2]
                add("formationE1",
                    {"t": t0, "e0p1": numv(vals[0]), "e1": numv(vals[1]),
                     "e10": numv(vals[2]), "e50": numv(vals[3])})
            elif k == "form" and len(t) >= 3:
                cell = numv(t[1])
                for j, v in enumerate(t[2:]):
                    add("form", {"t": t0, "cell": cell,
                                 "layer": float(j), "value": numv(v)})
    return exp


def cell_blocks(tokens):
    """Split the gated blocks of a printed `cell` / `pcell` line.

    The line is key/value pairs; the companion blocks come last and open
    with a sentinel key: `comp` (composition), `bo` (black oil) and `aPvt`
    (tabulated PVT). The serial cell block also has its own `s` slip key,
    remapped to the document column `slip`.
    """
    out = {"cell": {}, "comp": {}, "bo": {}, "tab": {}}
    mode = "cell"
    i = 0
    while i + 1 < len(tokens):
        k = tokens[i]
        v = tokens[i + 1]
        if mode == "cell" and k == "comp":
            mode = "comp"
        elif k == "bo" and mode in ("cell", "comp"):
            mode = "bo"
        elif k == "aPvt" and mode != "tab":
            mode = "tab"
        elif mode == "cell" and k == "s":
            k = "slip"
        out[mode][k] = v
        i += 2
    return out


# ---------------------------------------------------------------------------
# document vs printed rows
# ---------------------------------------------------------------------------
def row_problem(got, want, cols):
    if not isinstance(got, dict):
        return f"row is not an object: {got!r}"
    if set(got.keys()) != set(cols):
        return f"row keys {sorted(got.keys())}"
    extra = set(want.keys()) - set(cols)
    if extra:
        return f"printed keys not in schema: {sorted(extra)}"
    for k in cols:
        g = got[k]
        w = want.get(k, None)
        if w is None:
            if g is not None:
                return f"{k}: got {g!r} want null"
        elif isinstance(w, bool):
            if not isinstance(g, bool) or g is not w:
                return f"{k}: got {g!r} want {w!r}"
        elif isinstance(w, str):
            if not isinstance(g, str) or g != w:
                return f"{k}: got {g!r} want {w!r}"
        else:
            if isinstance(g, bool) or not isinstance(g, (int, float)):
                return f"{k}: got {g!r} want number {w!r}"
            if not near(g, w):
                return f"{k}: got {g!r} want {w!r}"
    return None


def table_check(tag, name, table, want_rows, cols):
    ok = (isinstance(table, dict)
          and table.get("kind") == "chuanflow-results-table"
          and table.get("version") == 1
          and isinstance(table.get("columns"), list)
          and isinstance(table.get("rows"), list))
    if not ok:
        check(f"{tag}: {name} table envelope", False)
        return
    colspecs = table["columns"]
    cols_ok = (all(isinstance(c, dict)
                   and set(c.keys()) == {"key", "label", "unit"}
                   and isinstance(c["key"], str)
                   and isinstance(c["label"], str)
                   and isinstance(c["unit"], str) for c in colspecs)
               and [c["key"] for c in colspecs] == cols)
    if not cols_ok:
        check(f"{tag}: {name} columns == pinned schema", False,
              f"got {[c.get('key') for c in colspecs]} want {cols}")
        return
    rows = table["rows"]
    if len(rows) != len(want_rows):
        check(f"{tag}: {name} row count", False,
              f"{len(rows)} vs {len(want_rows)}")
        return
    bad = None
    for i, (got, want) in enumerate(zip(rows, want_rows)):
        bad = row_problem(got, want, cols)
        if bad is not None:
            bad = f"row {i}: {bad}"
            break
    check(f"{tag}: {name} equals printed lines ({len(rows)} rows)",
          bad is None, "" if bad is None else bad)


def run_arm(tag, rel, expect_optional, expect_events=(), meta_expect=None,
            dyn_cols=None):
    """Three-run arm: without block, with block, with block again."""
    base, casedir = read_case(rel)
    d = tempfile.mkdtemp(prefix="cf733_" + tag.split()[0] + "_")
    try:
        rc0, out0, plain_dir = run_text(base, "plain", cwd=casedir)
        check(f"{tag}: plain run rc 0", rc0 == 0, f"rc={rc0}")
        check(f"{tag}: plain run writes no json",
              not any(f.endswith(".json") for f in os.listdir(plain_dir)))
        shutil.rmtree(plain_dir, ignore_errors=True)

        jp1 = os.path.join(d, "r1.json")
        rc1, out1, run1_dir = run_text(with_output(base, jp1), "with1",
                                       cwd=casedir)
        shutil.rmtree(run1_dir, ignore_errors=True)
        check(f"{tag}: json run rc 0", rc1 == 0, f"rc={rc1}")
        check(f"{tag}: stdout byte-identical with json block", out1 == out0)
        check(f"{tag}: json file written", os.path.exists(jp1))

        jp2 = os.path.join(d, "r2.json")
        rc2, out2, run2_dir = run_text(with_output(base, jp2), "with2",
                                       cwd=casedir)
        shutil.rmtree(run2_dir, ignore_errors=True)
        check(f"{tag}: second json run rc 0", rc2 == 0, f"rc={rc2}")
        with open(jp1, "rb") as f1, open(jp2, "rb") as f2:
            check(f"{tag}: two json runs byte-identical",
                  f1.read() == f2.read())

        doc, raw = load_json_strict(jp1)
        check(f"{tag}: document key order",
              list(doc.keys()) == ["kind", "version", "meta", "status",
                                   "series"]
              + (["events"] if "events" in doc else []),
              str(list(doc.keys())))
        check(f"{tag}: kind/version",
              doc.get("kind") == "chuanflow-twofluid-result"
              and doc.get("version") == 1)

        frames, solved = parse_frames(out1)
        exp_rows = build_expected(frames)
        network = bool(frames and frames[0]["net"])
        core = CORE_NET if network else CORE_SER

        meta = doc["meta"]
        check(f"{tag}: meta key set",
              set(meta.keys()) == {"kernel", "unitSystem", "mode", "pipes",
                                   "sections", "junctions", "dt", "endTime",
                                   "reportEvery", "adaptive"},
              str(sorted(meta.keys())))
        check(f"{tag}: meta kernel/unitSystem",
              meta.get("kernel") == "chflow-1d-twofluid"
              and meta.get("unitSystem") == "SI")
        check(f"{tag}: meta mode == printed trace shape",
              meta.get("mode") == ("network" if network else "serial"),
              f"{meta.get('mode')!r} vs "
              f"{'network' if network else 'serial'}")
        if meta_expect:
            for k, v in meta_expect.items():
                if isinstance(v, bool) or isinstance(v, str):
                    check(f"{tag}: meta.{k} == {v!r}", meta.get(k) == v,
                          f"got {meta.get(k)!r}")
                elif isinstance(v, int):
                    check(f"{tag}: meta.{k} == {v}", meta.get(k) == v,
                          f"got {meta.get(k)!r}")
                else:
                    check(f"{tag}: meta.{k} == {v}",
                          near(meta.get(k), v, 1e-12, 1e-15),
                          f"got {meta.get(k)!r}")

        status = doc["status"]
        check(f"{tag}: status key set",
              set(status.keys()) == {"frames", "steps", "finalTime",
                                     "completed"})
        check(f"{tag}: status.frames == printed frame headers",
              status.get("frames") == len(frames),
              f"{status.get('frames')} vs {len(frames)}")
        check(f"{tag}: status.steps == printed solved line",
              solved is not None and status.get("steps") == solved,
              f"{status.get('steps')} vs {solved}")
        check(f"{tag}: status.completed true",
              status.get("completed") is True)
        check(f"{tag}: status.finalTime == last frame clock",
              near(status.get("finalTime"), frames[-1]["t"], 1e-12, 1e-15),
              f"{status.get('finalTime')} vs {frames[-1]['t']}")

        series = doc["series"]
        events = doc.get("events", {})
        expect_optional = list(expect_optional)
        expect_events = list(expect_events)

        printed_optional = [n for n in list(SCHEMA) + sorted(DYNAMIC)
                            if n not in CORE_NET and n not in CORE_SER
                            and n not in EVENTS and len(exp_rows[n]) > 0]
        check(f"{tag}: printed optional families == declared expectation",
              sorted(printed_optional) == sorted(expect_optional),
              f"{sorted(printed_optional)} vs {sorted(expect_optional)}")
        check(f"{tag}: document series == core + printed families",
              sorted(series.keys()) == sorted(core + printed_optional),
              f"{sorted(series.keys())} vs {sorted(core + printed_optional)}")
        check(f"{tag}: events object present iff a journal printed",
              (len([n for n in EVENTS if exp_rows[n]]) > 0)
              == ("events" in doc))

        for name in core + printed_optional:
            if name not in series:
                continue
            cols = None
            if name in DYNAMIC:
                cols = (dyn_cols or {}).get(name)
                if cols is None:
                    check(f"{tag}: {name} column schema pinned", False,
                          "missing dyn_cols expectation")
                    continue
            else:
                cols = SCHEMA[name]
            table_check(tag, name, series[name], exp_rows[name], cols)

        printed_events = [n for n in SCHEMA
                          if n in EVENTS and len(exp_rows[n]) > 0]
        check(f"{tag}: printed event journals == declared expectation",
              sorted(printed_events) == sorted(expect_events),
              f"{sorted(printed_events)} vs {sorted(expect_events)}")
        check(f"{tag}: event tables == printed journals",
              sorted(events.keys()) == sorted(printed_events),
              f"{sorted(events.keys())} vs {sorted(printed_events)}")
        for name in printed_events:
            if name in events:
                table_check(tag, name, events[name], exp_rows[name],
                            SCHEMA[name])
    finally:
        shutil.rmtree(d, ignore_errors=True)


def contract_checks():
    base, casedir = read_case("twoFluidResultJson/caseNetworkComposition.dict")
    d = tempfile.mkdtemp(prefix="cf733_contract_")
    try:
        rc, out, rd = run_text(base, "plain", cwd=casedir)
        check("contract: plain run writes no json file",
              rc == 0 and not any(f.endswith(".json")
                                  for f in os.listdir(rd)))
        shutil.rmtree(rd, ignore_errors=True)
        rc, out, rd = run_text(base + "\noutput { }\n", "empty", cwd=casedir)
        check("contract: empty output block runs and writes no json",
              rc == 0 and not any(f.endswith(".json")
                                  for f in os.listdir(rd)))
        shutil.rmtree(rd, ignore_errors=True)
        rc, out, rd = run_text(base + '\noutput { vtk "x.vtk"; }\n', "badkey",
                               cwd=casedir)
        check("contract: unknown output key refused loud",
              rc != 0 and "twoFluid output: unknown key" in out,
              f"rc={rc} out={out[-120:]}")
        shutil.rmtree(rd, ignore_errors=True)
        missing = os.path.join(d, "no_such_dir", "out.json")
        rc, out, rd = run_text(base + f'\noutput {{ json "{missing}"; }}\n',
                               "badpath", cwd=casedir)
        check("contract: unopenable path refused loud",
              rc != 0 and "1d result json: cannot open" in out,
              f"rc={rc} out={out[-160:]}")
        shutil.rmtree(rd, ignore_errors=True)
    finally:
        shutil.rmtree(d, ignore_errors=True)


def main():
    if not os.path.exists(EXE):
        print("missing executable: " + EXE)
        sys.exit(2)

    arms = [
        ("A network core", "twoFluidNetworkLoop/case.dict", [], [], {'pipes': 5, 'sections': 33, 'junctions': 3, 'dt': 0.1, 'endTime': 1000, 'reportEvery': 100, 'adaptive': False, 'mode': 'network'}, {}),
        ("B network composition", "twoFluidResultJson/caseNetworkComposition.dict", ['pcellComposition', 'staticHold'], [], {'pipes': 2, 'sections': 8, 'junctions': 1, 'dt': 0.005, 'endTime': 0.02, 'reportEvery': 2, 'adaptive': False, 'mode': 'network'}, {'pcellComposition': ['t', 'pipe', 'cell', 'comp', 'z0', 'z1', 'z2']}),
        ("C network blackOil", "twoFluidResultJson/caseNetworkBlackOil.dict", ['pcellBlackOil', 'staticHold'], [], {'pipes': 2, 'sections': 8, 'junctions': 1, 'dt': 0.005, 'endTime': 0.02, 'reportEvery': 2, 'adaptive': False, 'mode': 'network'}, {'pcellBlackOil': ['t', 'pipe', 'cell', 'bo', 'rs', 'rL', 'rG', 'muL', 'muG']}),
        ("D gasLift", "twoFluidGasLift/case.dict", ['face', 'gasLift'], [], {'pipes': 1, 'sections': 20, 'junctions': 0, 'dt': 0.02, 'endTime': 6, 'reportEvery': 1, 'adaptive': False, 'mode': 'serial'}, {}),
        ("E composition", "twoFluidComposition/case.dict", ['cellComposition', 'face'], [], {'pipes': 1, 'sections': 10, 'junctions': 0, 'dt': 0.1, 'endTime': 20, 'reportEvery': 1, 'adaptive': False, 'mode': 'serial'}, {'cellComposition': ['t', 'cell', 'comp', 'z0', 'z1', 'z2']}),
        ("F blackOil", "twoFluidBlackOil/caseLine.dict", ['cellBlackOil', 'face'], [], {'pipes': 1, 'sections': 10, 'junctions': 0, 'dt': 0.02, 'endTime': 0.3, 'reportEvery': 1, 'adaptive': False, 'mode': 'serial'}, {'cellBlackOil': ['t', 'cell', 'bo', 'rs', 'rL', 'rG', 'muL', 'muG']}),
        ("G realEos", "twoFluidRealEos/caseLine.dict", ['cellComposition', 'face'], [], {'pipes': 1, 'sections': 10, 'junctions': 0, 'dt': 0.02, 'endTime': 0.3, 'reportEvery': 1, 'adaptive': False, 'mode': 'serial'}, {'cellComposition': ['t', 'cell', 'comp', 'z0', 'z1', 'z2', 'rG', 'rL', 'y0', 'y1', 'y2']}),
        ("H gasComposition", "twoFluidGasComposition/caseGas.dict", ['cellComposition', 'face'], [], {'pipes': 1, 'sections': 10, 'junctions': 0, 'dt': 0.02, 'endTime': 0.3, 'reportEvery': 1, 'adaptive': False, 'mode': 'serial'}, {'cellComposition': ['t', 'cell', 'comp', 'z0', 'z1', 'z2', 'rG', 'rL', 'y0', 'y1', 'y2', 'gY0', 'gY1', 'gY2']}),
        ("I threePhaseComposition", "twoFluidResultJson/caseThreePhaseComposition.dict", ['cellComposition', 'face', 'threePhase'], [], {'pipes': 1, 'sections': 10, 'junctions': 0, 'dt': 0.1, 'endTime': 3, 'reportEvery': 1, 'adaptive': False, 'mode': 'serial'}, {'cellComposition': ['t', 'cell', 'comp', 'bO', 'bW', 'wV', 'wO', 'wA', 'bcl', 'z0', 'z1', 'z2', 'z3']}),
        ("J threePhaseConservation", "twoFluidThreePhase/caseLine.dict", ['face3'], [], {'pipes': 1, 'sections': 12, 'junctions': 0, 'dt': 0.01, 'endTime': 2, 'reportEvery': 1, 'adaptive': False, 'mode': 'serial'}, {}),
        ("K fullyCoupled", "twoFluidFullyCoupledRealGas/case.dict", ['cellComposition', 'face', 'fcp', 'fcpface', 'thermal'], [], {'pipes': 1, 'sections': 10, 'junctions': 0, 'dt': 0.02, 'endTime': 0.1, 'reportEvery': 1, 'adaptive': False, 'mode': 'serial'}, {'cellComposition': ['t', 'cell', 'comp', 'z0', 'z1', 'rG', 'rL', 'y0', 'y1']}),
        ("L acoustics", "twoFluidRealAcoustics/caseGas.dict", ['aunode', 'cellComposition', 'face'], [], {'pipes': 1, 'sections': 60, 'junctions': 0, 'dt': 0.02, 'endTime': 0.2, 'reportEvery': 1, 'adaptive': False, 'mode': 'serial'}, {'cellComposition': ['t', 'cell', 'comp', 'z0', 'z1', 'rG', 'rL', 'y0', 'y1']}),
        ("M risk", "twoFluidRiskReport/case.dict", ['face', 'riskCorrosion', 'riskErosion', 'riskHydrate', 'stratified', 'thermal'], [], {'pipes': 1, 'sections': 20, 'junctions': 0, 'dt': 0.05, 'endTime': 20, 'reportEvery': 50, 'adaptive': False, 'mode': 'serial'}, {}),
        ("N zonePvt", "twoFluidZonePvtTable/caseMixed.dict", ['cellComposition', 'cellTabPvt', 'face'], [], {'pipes': 1, 'sections': 10, 'junctions': 0, 'dt': 0.02, 'endTime': 0.2, 'reportEvery': 1, 'adaptive': False, 'mode': 'serial'}, {'cellComposition': ['t', 'cell', 'comp', 'z0', 'z1', 'z2'], 'cellTabPvt': ['t', 'cell', 'aPvt', 'mG', 'pPvt', 'rGt', 'rLt', 'muLt', 'muGt']}),
        ("O waterMomentum", "twoFluidWaterMomentum/caseFlow.dict", ['waterMom'], [], {'pipes': 1, 'sections': 20, 'junctions': 0, 'dt': 0.02, 'endTime': 1, 'reportEvery': 1, 'adaptive': False, 'mode': 'serial'}, {}),
        ("P yield", "twoFluidPressureYield/case.dict", ['staticHold'], [], {'pipes': 1, 'sections': 4, 'junctions': 0, 'dt': 0.005, 'endTime': 0.4, 'reportEvery': 20, 'adaptive': False, 'mode': 'serial'}, {}),
        ("Q adaptive", "twoFluidResultJson/caseAdaptive.dict", ['staticHold'], [], {'pipes': 1, 'sections': 4, 'junctions': 0, 'dt': 0.01, 'endTime': 0.05, 'reportEvery': 1, 'adaptive': True, 'mode': 'serial'}, {}),
        ("R plug", "twoFluidResultJson/casePlugPropagation.dict", ['face', 'plug', 'plugLump', 'plugTravel', 'thermal'], [], {'pipes': 1, 'sections': 50, 'junctions': 0, 'dt': 0.004, 'endTime': 2, 'reportEvery': 5, 'adaptive': False, 'mode': 'serial'}, {}),
        ("S slugStatsOut", "twoFluidSlugStatsOut/case.dict", ['slugCount', 'slugStats', 'slugbody', 'slugtrack', 'slugtrackCount'], ['slugtrackEvent'], {'pipes': 1, 'sections': 20, 'junctions': 0, 'dt': 0.05, 'endTime': 60, 'reportEvery': 1, 'adaptive': False, 'mode': 'serial'}, {}),
        ("T slugCapture", "twoFluidSlugCapture/caseFront.dict", ['slugcap', 'slugcapStats'], ['slugcapEvent'], {'pipes': 1, 'sections': 40, 'junctions': 0, 'dt': 0.05, 'endTime': 40, 'reportEvery': 1, 'adaptive': False, 'mode': 'serial'}, {}),
        ("U slugPulse", "twoFluidSlugPulse/case.dict", ['slugCount', 'slugbody'], [], {'pipes': 1, 'sections': 40, 'junctions': 0, 'dt': 0.05, 'endTime': 120, 'reportEvery': 10, 'adaptive': False, 'mode': 'serial'}, {}),
        ("V zoneTracking", "twoFluidResultJson/caseZoneTracking.dict", ['cellComposition', 'face', 'zoneTracking', 'zoneTrackingZone'], [], {'pipes': 1, 'sections': 10, 'junctions': 0, 'dt': 0.1, 'endTime': 10, 'reportEvery': 1, 'adaptive': False, 'mode': 'serial'}, {'cellComposition': ['t', 'cell', 'comp', 'z0', 'z1', 'z2']}),
        ("W slugstat", "twoFluidSlugStats/case.dict", ['slugstat', 'stratified'], [], {'pipes': 1, 'sections': 20, 'junctions': 0, 'dt': 0.5, 'endTime': 300, 'reportEvery': 1, 'adaptive': False, 'mode': 'serial'}, {}),
        ("X sandProd", "twoFluidSandProduction/case.dict", ['face', 'sandprod', 'sandprodP', 'stratified'], [], {'pipes': 1, 'sections': 20, 'junctions': 0, 'dt': 2, 'endTime': 1000, 'reportEvery': 1, 'adaptive': False, 'mode': 'serial'}, {}),
        ("Y titration", "twoFluidAsphalteneTitration/case.dict", ['titration'], [], {'pipes': 1, 'sections': 10, 'junctions': 0, 'dt': 2, 'endTime': 100, 'reportEvery': 1, 'adaptive': False, 'mode': 'serial'}, {}),
        ("Z sandClamp", "twoFluidSandClamp/case.dict", ['sandclamp'], [], {'pipes': 1, 'sections': 10, 'junctions': 0, 'dt': 0.5, 'endTime': 10, 'reportEvery': 1, 'adaptive': False, 'mode': 'serial'}, {}),
        ("AA htcMap", "twoFluidHtcMap/caseSlug.dict", ['face', 'htcMap', 'thermal'], [], {'pipes': 1, 'sections': 4, 'junctions': 0, 'dt': 0.01, 'endTime': 0.03, 'reportEvery': 1, 'adaptive': False, 'mode': 'serial'}, {}),
        ("AB phaseFlash", "twoFluidPhaseFlash/caseBoil.dict", ['cellComposition', 'face', 'phaseThermal', 'satFlash', 'staticHold', 'thermal'], [], {'pipes': 1, 'sections': 4, 'junctions': 0, 'dt': 0.05, 'endTime': 0.15, 'reportEvery': 1, 'adaptive': False, 'mode': 'serial'}, {'cellComposition': ['t', 'cell', 'comp', 'z0', 'z1', 'rG', 'rL', 'y0', 'y1']}),
        ("AC formation", "twoFluidResultJson/caseFormationSemiInfinite.dict", ['form', 'formation', 'formationE1', 'thermal'], [], {'pipes': 1, 'sections': 20, 'junctions': 0, 'dt': 1, 'endTime': 10, 'reportEvery': 5, 'adaptive': False, 'mode': 'serial'}, {}),
        ("AD hydrateBlockage", "twoFluidHydrateBlockage/case.dict", ['face', 'stratified', 'thermal'], [], {'pipes': 1, 'sections': 20, 'junctions': 0, 'dt': 0.05, 'endTime': 20, 'reportEvery': 1, 'adaptive': False, 'mode': 'serial'}, {}),
        ("AE hydrateDeposit", "twoFluidHydrateDeposit/case.dict", ['face', 'thermal'], [], {'pipes': 1, 'sections': 20, 'junctions': 0, 'dt': 1, 'endTime': 400, 'reportEvery': 1, 'adaptive': False, 'mode': 'serial'}, {}),
        ("AF waxDeposit", "twoFluidWaxDeposit/case.dict", ['stratified', 'thermal'], [], {'pipes': 1, 'sections': 25, 'junctions': 0, 'dt': 2, 'endTime': 1000, 'reportEvery': 1, 'adaptive': False, 'mode': 'serial'}, {}),
        ("AG scaleDeposit", "twoFluidScaleDeposit/case.dict", ['face', 'stratified'], [], {'pipes': 1, 'sections': 20, 'junctions': 0, 'dt': 2, 'endTime': 1000, 'reportEvery': 1, 'adaptive': False, 'mode': 'serial'}, {}),
        ("AH freezeout", "twoFluidFreezeout/case.dict", ['thermal'], [], {'pipes': 1, 'sections': 20, 'junctions': 0, 'dt': 10, 'endTime': 2000, 'reportEvery': 1, 'adaptive': False, 'mode': 'serial'}, {}),
        ("AI asphalteneOnset", "twoFluidAsphalteneOnset/case.dict", [], [], {'pipes': 1, 'sections': 20, 'junctions': 0, 'dt': 2, 'endTime': 200, 'reportEvery': 1, 'adaptive': False, 'mode': 'serial'}, {}),
        ("AJ scaleSaturation", "twoFluidScaleSaturation/case.dict", [], [], {'pipes': 1, 'sections': 10, 'junctions': 0, 'dt': 10, 'endTime': 200, 'reportEvery': 1, 'adaptive': False, 'mode': 'serial'}, {}),
        ("AK calciteKinetics", "twoFluidCalciteKinetics/case.dict", [], [], {'pipes': 1, 'sections': 10, 'junctions': 0, 'dt': 10, 'endTime': 200, 'reportEvery': 1, 'adaptive': False, 'mode': 'serial'}, {}),
        ("AL entrained", "twoFluidEntrained/case.dict", [], [], {'pipes': 1, 'sections': 20, 'junctions': 0, 'dt': 0.1, 'endTime': 400, 'reportEvery': 100, 'adaptive': False, 'mode': 'serial'}, {}),
        ("AM inhibitor", "twoFluidInhibitor/case.dict", ['face', 'thermal'], [], {'pipes': 1, 'sections': 10, 'junctions': 0, 'dt': 0.5, 'endTime': 800, 'reportEvery': 160, 'adaptive': False, 'mode': 'serial'}, {}),
        ("AN emulsion", "twoFluidEmulsion/case.dict", [], [], {'pipes': 1, 'sections': 20, 'junctions': 0, 'dt': 0.1, 'endTime': 400, 'reportEvery': 100, 'adaptive': False, 'mode': 'serial'}, {}),
        ("AO emulsionYield", "twoFluidEmulsionRheology/caseYield.dict", [], [], {'pipes': 1, 'sections': 20, 'junctions': 0, 'dt': 0.02, 'endTime': 1, 'reportEvery': 1, 'adaptive': False, 'mode': 'serial'}, {}),
        ("AP emulsionSolids", "twoFluidEmulsionRheology/caseSolids.dict", ['thermal'], [], {'pipes': 1, 'sections': 10, 'junctions': 0, 'dt': 1, 'endTime': 60, 'reportEvery': 1, 'adaptive': False, 'mode': 'serial'}, {}),
        ("AQ sandTransport", "twoFluidSandTransport/case.dict", [], [], {'pipes': 1, 'sections': 10, 'junctions': 0, 'dt': 0.5, 'endTime': 50, 'reportEvery': 20, 'adaptive': False, 'mode': 'serial'}, {}),
        ("AR sandCriterion", "twoFluidSandCriterion/case.dict", [], [], {'pipes': 1, 'sections': 10, 'junctions': 0, 'dt': 1, 'endTime': 500, 'reportEvery': 1, 'adaptive': False, 'mode': 'serial'}, {}),
        ("AS purge", "twoFluidResultJson/casePurge.dict", ['face', 'purge'], ['purgeEvent'], {'pipes': 1, 'sections': 20, 'junctions': 0, 'dt': 0.02, 'endTime': 12, 'reportEvery': 1, 'adaptive': False, 'mode': 'serial'}, {}),
        ("AT pigging", "twoFluidResultJson/casePigging.dict", ['cellComposition', 'face', 'pig'], ['pigArrivals'], {'pipes': 1, 'sections': 10, 'junctions': 0, 'dt': 0.1, 'endTime': 20, 'reportEvery': 1, 'adaptive': False, 'mode': 'serial'}, {'cellComposition': ['t', 'cell', 'comp', 'z0', 'z1', 'z2']}),
        ("AU terrain", "twoFluidResultJson/caseTerrainMechanistic.dict", ['terrainCount', 'terrainDeposits', 'terrainDip', 'terrainSlug'], [], {'pipes': 4, 'sections': 50, 'junctions': 0, 'dt': 0.01, 'endTime': 6, 'reportEvery': 60, 'adaptive': False, 'mode': 'serial'}, {'terrainSlug': ['t', 'slug', 'front', 'vol', 'from', 'us', 'c0uM', 'uj', 'xv', 'cfront', 'pick', 'dep', 'af', 'uf', 'psum', 'dsum', 'active']}),
    ]
    for tag, rel, opt, ev, meta, dyn in arms:
        run_arm(tag, rel, opt, ev, meta_expect=meta, dyn_cols=dyn)
    contract_checks()

    print("\n%d checks, %d failed" % (accepted + len(fails), len(fails)))
    if fails:
        print("FAILED: " + ", ".join(fails))
        sys.exit(1)


if __name__ == "__main__":
    main()
