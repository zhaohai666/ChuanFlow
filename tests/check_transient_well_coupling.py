#!/usr/bin/env python3
"""5.536 (WELLCOUP): reservoir-wellbore-surface coupling on the transient
network (chflow-1d-transient).

usage: check_transient_well_coupling.py <solver> <case.dict>

The case is ONE coupled chain: a depleting reservoir feeds the bottomhole
node BH, the wellbore pipe Well lifts through an ESP into the wellhead
separator vessel WH, and the outlet pipe Out passes the wellhead stream on to
the fixed sales pressure node B. The new kernel arm is the reservoir
material balance, opt-in via `reservoirVolume` + `compressibility` on a
`reservoir{}` entry:
    q_n     = J * max(p_res_{n-1} - p_BH,n, 0)        (PI law, latched active)
    p_res_n = p_res_{n-1} - dt * q_n / (V * ct)
    produced_n = produced_{n-1} + dt * q_n
printed on a 17-digit `reservoirDep` line (absent, every existing trace is
byte-identical). The checker replays, from the printed rows alone:
  * the reservoir pressure ODE and cumulative produced volume (reservoirDep),
    plus the 12-digit `reservoir` line identities (q, gasq, vol = produced,
    ub = dp = p_res - p_BH, killmud, sidpp);
  * the ESP speed schedule (closed-form first-order lag, or the instant step
    when speedTau <= 0) and its affinity-scaled quadratic head, against the
    `pipe <Well> esp speed .. head ..` and `pumpOut` lines;
  * the wellbore and outlet pipe momentum rows from the printed branchOut
    terms (inertia/dt*(q_n - q_{n-1}) = dpbr - dpgbr - dpfbr - dpabr + pumpdp);
  * the free-node pressure rows of BH (reservoir PI term - well rate) and WH
    (well rate - outlet - station liquid off-take - station gas vent);
  * the station separator at WH: holdup transport (upwind liquid fluxes +
    reservoir liquid share), level-controller off-take, back-pressure gas
    outlet, cumulative integrators, trip/alarm and geometry identities.
Arms: the declared coupled case, a larger-pore-volume (slower depletion)
variant, an instant ESP step (speedTau 0) variant, the no-depletion twin
(no reservoirDep line, constant reservoir pressure), the no-station twin,
and the loud refusals of the material-balance grammar.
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
DT = 0.002
G = 9.80665
RHO = 850.0
BH_VOL, BH_BULK = 10.0, 1.0e8
WH_VOL, WH_BULK = 1.0, 2.0e8
P_B = 1.0e5
PIPE_AREA = 0.25 * 3.141592653589793 * 0.03 * 0.03
INERTIA = RHO * 1.0 / PIPE_AREA          # rho L / A for every pipe here
WELL_ELEV = 200.0
# reservoir RES
RES = dict(p0=2.0e7, J=1.0e-9, fg=0.2, depth=2000.0,
           V=1.0e4, ct=1.0e-12)
RES["storage"] = RES["V"] * RES["ct"]
# ESP W on pipe Well
ESP = dict(stages=1.0, h0=150.0, hq=60.0, qr=0.02,
           speed0=1.6, speedCmd=1.2, tCmd=0.4, tau=0.15)
# station SEP at WH
SEP = dict(node="WH", area=1.0, setpoint=0.4, gain=0.02, maxRate=0.004,
           gasP=6.5e5, gasC=5.0e-9, trip=0.9)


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
                       "esp": None, "dep": None, "station": None,
                       "pump": None, "branch": {}, "res": None}
                frames.append(cur)
            except ValueError:
                pass
        elif cur is None:
            continue
        elif tok[0] == "node":
            cur["nodes"][tok[1]] = (float(tok[tok.index("p") + 1]),
                                    float(tok[tok.index("alpha") + 1]))
        elif tok[0] == "pipe":
            if "esp" in tok:
                cur["esp"] = (float(tok[tok.index("speed") + 1]),
                              float(tok[tok.index("head") + 1]))
            else:
                cur["pipes"][tok[1]] = float(tok[tok.index("Q") + 1])
        elif tok[0] == "reservoirDep":
            cur["dep"] = {"name": tok[1],
                          "pressure": float(tok[tok.index("pressure") + 1]),
                          "storage": float(tok[tok.index("storage") + 1]),
                          "produced": float(tok[tok.index("produced") + 1])}
        elif tok[0] == "reservoir":
            cur["res"] = {"name": tok[1], "node": tok[3],
                          "q": float(tok[tok.index("q") + 1]),
                          "gasq": float(tok[tok.index("gasq") + 1]),
                          "vol": float(tok[tok.index("vol") + 1]),
                          "ub": int(tok[tok.index("ub") + 1]),
                          "dp": float(tok[tok.index("dp") + 1]),
                          "killmud": float(tok[tok.index("killmud") + 1]),
                          "sidpp": float(tok[tok.index("sidpp") + 1])}
        elif tok[0] == "station":
            d = {"name": tok[1], "node": tok[3]}
            for key in ("level", "vliq", "vgas", "qliq", "qgas", "qcarry",
                        "cumliq", "cumgas", "cumcarry"):
                d[key] = float(tok[tok.index(key) + 1])
            d["trip"] = int(tok[tok.index("trip") + 1])
            d["alarm"] = int(tok[tok.index("alarm") + 1])
            cur["station"] = d
        elif tok[0] == "pumpOut":
            cur["pump"] = {"pipe": tok[1],
                           "speed": float(tok[tok.index("pumpspeed") + 1]),
                           "head": float(tok[tok.index("pumphead") + 1]),
                           "dp": float(tok[tok.index("pumpdp") + 1]),
                           "qt": float(tok[tok.index("pumpqt") + 1])}
        elif tok[0] == "branchOut":
            cur["branch"][tok[1]] = {
                "dpbr": float(tok[tok.index("dpbr") + 1]),
                "dpfbr": float(tok[tok.index("dpfbr") + 1]),
                "dpgbr": float(tok[tok.index("dpgbr") + 1]),
                "dpabr": float(tok[tok.index("dpabr") + 1])}
    return frames


def esp_speed(esp, t):
    if t < esp["tCmd"]:
        return esp["speed0"]
    if not (esp["tau"] > 0):
        return esp["speedCmd"]
    return esp["speedCmd"] + (esp["speed0"] - esp["speedCmd"]) * \
        math.exp(-(t - esp["tCmd"]) / esp["tau"])


def esp_head(esp, q, n):
    h = esp["stages"] * (n * n * esp["h0"] - (esp["h0"] - esp["hq"])
                         * q * q / (esp["qr"] * esp["qr"]))
    return max(h, 0.0)


def replay(frames, res, esp, tag):
    w = {"dep_p": 0.0, "dep_prod": 0.0, "res_line": 0.0, "speed": 0.0,
         "head": 0.0, "pumpdp": 0.0, "mom": 0.0, "row_bh": 0.0,
         "row_wh": 0.0, "law": 0.0, "mass_bh": 0.0, "mass_wh": 0.0,
         "gas": 0.0, "cum": 0.0, "geom": 0.0, "trip": 0.0}
    seen = {"vent": 0, "drives": 0, "speed_mid": 0}
    storage = res["V"] * res["ct"]
    p_res = res["p0"]
    prod = 0.0
    for n in range(1, len(frames)):
        f0, f = frames[n - 1], frames[n]
        dl = f["dep"]
        w["dep_p"] = max(w["dep_p"],
                         abs(dl["storage"] - storage) if dl else 1e30)
        # ---- reservoir PI + material balance -------------------------------
        p_bh_prev = f0["nodes"]["BH"][0]
        p_bh = f["nodes"]["BH"][0]
        active = p_bh_prev < p_res
        q_law = res["J"] * max(p_res - p_bh, 0.0) if active else 0.0
        # the commit books qIn = max(J (p_res - p_node_new), 0) whenever the
        # step's flux was solved active; the two agree when the latch held
        q_book = max(res["J"] * (p_res - p_bh), 0.0) if active else 0.0
        w["res_line"] = max(w["res_line"], abs(f["res"]["q"] - q_book))
        if dl is not None:
            p_res_new = p_res - DT * q_book / storage
            prod_new = prod + DT * q_book
            w["dep_p"] = max(w["dep_p"], abs(dl["pressure"] - p_res_new))
            w["dep_prod"] = max(w["dep_prod"],
                                abs(dl["produced"] - prod_new))
            p_res, prod = p_res_new, prod_new
        else:
            w["dep_p"] = 1e30
        w["res_line"] = max(
            w["res_line"],
            abs(f["res"]["gasq"] - f["res"]["q"] * res["fg"]),
            abs(f["res"]["vol"] - prod) if dl else 0.0,
            abs(f["res"]["dp"] - (p_res - p_bh)) if dl else 0.0,
            abs(f["res"]["killmud"] - p_res / (G * res["depth"])) if dl else 0.0,
            abs(f["res"]["sidpp"] - (p_res - RHO * G * res["depth"]))
            if dl else 0.0,
            abs(f["res"]["ub"] - (1 if p_res > p_bh else 0)) if dl else 0.0)
        # ---- ESP speed, head, pump readout ---------------------------------
        n_exp = esp_speed(esp, f["t"])
        if 0 < n_exp < esp["speed0"] - 1e-12:
            seen["speed_mid"] += 1
        q_well = f["pipes"]["Well"]
        q_out = f["pipes"]["Out"]
        h_exp = esp_head(esp, q_well, n_exp)
        w["speed"] = max(w["speed"],
                         abs(f["esp"][0] - n_exp) if f["esp"] else 1e30)
        w["head"] = max(w["head"],
                        abs(f["esp"][1] - h_exp) if f["esp"] else 1e30)
        pu = f["pump"]
        w["speed"] = max(w["speed"], abs(pu["speed"] - n_exp))
        w["head"] = max(w["head"], abs(pu["head"] - h_exp))
        w["pumpdp"] = max(w["pumpdp"],
                          abs(pu["dp"] - RHO * G * h_exp),
                          abs(pu["qt"] - q_well))
        # ---- pipe momentum rows from the printed branchOut terms ----------
        for pname, elev in (("Well", WELL_ELEV), ("Out", 0.0)):
            b = f["branch"][pname]
            dq = (f["pipes"][pname] - f0["pipes"][pname]) / DT * INERTIA
            pump = pu["dp"] if pname == "Well" else 0.0
            rhs = b["dpbr"] - b["dpgbr"] - b["dpfbr"] - b["dpabr"] + pump
            w["mom"] = max(w["mom"], abs(dq - rhs))
        # ---- free-node pressure rows ---------------------------------------
        # BH: storage = reservoir influx - well rate
        stor_bh = BH_VOL / (BH_BULK * DT) * (p_bh - p_bh_prev)
        r_bh = stor_bh - (q_book - q_well)
        w["row_bh"] = max(w["row_bh"], abs(r_bh))
        # WH: storage = well rate - outlet - station liquid off-take - gas vent
        s0, s = f0["station"], f["station"]
        p_wh_prev = f0["nodes"]["WH"][0]
        p_wh = f["nodes"]["WH"][0]
        L_prev = s0["vliq"] / SEP["area"]
        u = SEP["gain"] * (L_prev - SEP["setpoint"])
        qbar = min(SEP["maxRate"], max(0.0, u))
        if qbar >= SEP["maxRate"]:
            seen["drives"] += 1
        stor_wh = WH_VOL / (WH_BULK * DT) * (p_wh - p_wh_prev)
        r_wh = stor_wh - (q_well - q_out - qbar - s["qgas"])
        w["row_wh"] = max(w["row_wh"], abs(r_wh))
        # ---- station vessel replay -----------------------------------------
        a_bh0 = f0["nodes"]["BH"][1]
        a_wh0 = f0["nodes"]["WH"][1]
        # liquid transport (upwind at the committed rates; B fixed alpha 0)
        oldL_bh = s0["vliq"] if s0 else 0.0
        # BH holdup lives on the node, not a station; track it from the node
        vbh_prev = f0["nodes"]["BH"][1] * BH_VOL
        vbh_pre = vbh_prev - DT * q_well * a_bh0           # Well BH -> WH
        vbh_new = vbh_pre + DT * q_book * (1.0 - res["fg"])
        w["mass_bh"] = max(w["mass_bh"],
                           abs(vbh_new - f["nodes"]["BH"][1] * BH_VOL))
        vwh_prev = s0["vliq"]
        vwh_pre = vwh_prev + DT * q_well * a_bh0 - DT * q_out * a_wh0
        qact = min(qbar, vwh_pre / DT if vwh_pre > 0 else 0.0)
        w["law"] = max(w["law"], abs(s["qliq"] - qact))
        vwh_new = vwh_pre - DT * qact
        carry = max(0.0, vwh_new - 1.0)                     # capacity = V
        vwh_new = min(vwh_new, 1.0)
        w["mass_wh"] = max(w["mass_wh"], abs(s["vliq"] - vwh_new),
                           abs(s["cumliq"] - s0["cumliq"] - DT * s["qliq"]),
                           abs(s["cumcarry"] - s0["cumcarry"]
                               - DT * s["qcarry"]),
                           abs(s["qcarry"] * DT - carry))
        qg = SEP["gasC"] * max(p_wh - SEP["gasP"], 0.0) if not s["trip"] else 0.0
        w["gas"] = max(w["gas"], abs(s["qgas"] - qg),
                       abs(s["cumgas"] - s0["cumgas"] - DT * s["qgas"]))
        if qg > 0:
            seen["vent"] += 1
        w["cum"] = max(w["cum"],
                       abs(s["level"] - s["vliq"] / SEP["area"]),
                       abs(s["vgas"] - (WH_VOL - s["vliq"])),
                       abs(s["vliq"] - f["nodes"]["WH"][1] * WH_VOL))
        alarm = 1 if s["level"] >= SEP["trip"] else 0
        trip_exp = s0["trip"] or (1 if s0["level"] >= SEP["trip"] else 0)
        if alarm != s["alarm"] or int(bool(trip_exp)) != s["trip"]:
            w["trip"] = max(w["trip"], 1.0)
    return w, seen


def check_case(out, res, esp, tag):
    frames = parse(out)
    ok(f"{tag}: {len(frames)} frames parsed", len(frames) > 1)
    ok(f"{tag}: one reservoirDep + station + pump row per frame",
       all(f["dep"] is not None and f["station"] is not None
           and f["pump"] is not None and f["esp"] is not None
           for f in frames))
    ok(f"{tag}: frame clock is n*dt",
       all(abs(f["t"] - n * DT) < 1e-12 for n, f in enumerate(frames)))
    w, seen = replay(frames, res, esp, tag)
    ok(f"{tag}: reservoir pressure ODE replayed (p_res -= dt q/storage)",
       w["dep_p"] < 1e-4, f"max {w['dep_p']:.3e} Pa")
    ok(f"{tag}: cumulative produced volume replayed",
       w["dep_prod"] < 1e-9, f"max {w['dep_prod']:.3e} m3")
    ok(f"{tag}: 12-digit reservoir line identities (q/gasq/vol/dp/mud/sidpp)",
       w["res_line"] < 1e-2, f"max {w['res_line']:.3e}")
    ok(f"{tag}: ESP speed schedule replayed (closed-form lag)",
       w["speed"] < 1e-9, f"max {w['speed']:.3e}")
    ok(f"{tag}: ESP affinity head replayed",
       w["head"] < 1e-8, f"max {w['head']:.3e}")
    ok(f"{tag}: pumpOut readout identities",
       w["pumpdp"] < 1e-3, f"max {w['pumpdp']:.3e}")
    ok(f"{tag}: wellbore and outlet momentum rows replayed from branchOut",
       w["mom"] < 1e-2, f"max {w['mom']:.3e} Pa")
    ok(f"{tag}: BH pressure row carries reservoir PI minus well rate",
       w["row_bh"] < 1e-6, f"max {w['row_bh']:.3e}")
    ok(f"{tag}: WH pressure row carries well - outlet - drain - vent",
       w["row_wh"] < 1e-6, f"max {w['row_wh']:.3e}")
    ok(f"{tag}: BH holdup (reservoir liquid share) replayed",
       w["mass_bh"] < 1e-9, f"max {w['mass_bh']:.3e}")
    ok(f"{tag}: WH separator holdup/off-take/carryover replayed",
       w["mass_wh"] < 1e-9, f"max {w['mass_wh']:.3e}")
    ok(f"{tag}: WH gas back-pressure valve replayed",
       w["gas"] < 1e-9, f"max {w['gas']:.3e}")
    ok(f"{tag}: separator geometry + cumulative identities",
       w["cum"] < 1e-9, f"max {w['cum']:.3e}")
    ok(f"{tag}: alarm/trip replay", w["trip"] == 0.0)
    return frames, seen


# =========================== declared coupled case =========================
rc, out = run_text(BASE)
ok("declared case ran", rc == 0, f"rc={rc}")
frames, seen = check_case(out, RES, ESP, "main")
end = frames[-1]
ok("main: reservoir depletes and produces",
   abs(frames[0]["dep"]["pressure"] - RES["p0"]) < 1e-9
   and end["dep"]["pressure"] < RES["p0"] - 1e6
   and end["dep"]["produced"] > 0.01
   and end["res"]["dp"] > 0,
   f"p_res {end['dep']['pressure']:.6g} produced "
   f"{end['dep']['produced']:.4g}")
ok("main: ESP speed lags down through the command",
   seen["speed_mid"] > 0
   and abs(frames[0]["esp"][0] - ESP["speed0"]) < 1e-12
   and end["esp"][0] < ESP["speedCmd"] + 0.05
   and end["esp"][0] > ESP["speedCmd"],
   f"N_end {end['esp'][0]}")
ok("main: ESP head follows speed^2 and the rate",
   end["esp"][1] < frames[0]["esp"][1] and end["pump"]["dp"] > 0)
ok("main: all three links carry flow (reservoir -> well -> outlet)",
   end["res"]["q"] > 0 and end["pipes"]["Well"] > 0
   and end["pipes"]["Out"] > 0)
ok("main: separator drains in the proportional region (never clamped)",
   seen["drives"] == 0 and end["station"]["qliq"] > 0
   and end["station"]["qliq"] < SEP["maxRate"],
   f"qliq {end['station']['qliq']}")
ok("main: separator vents above its back-pressure setpoint",
   seen["vent"] > 0 and end["station"]["qgas"] > 0
   and frames[-1]["nodes"]["WH"][0] > SEP["gasP"],
   f"p_WH {frames[-1]['nodes']['WH'][0]}")
ok("main: wellhead level draws down toward the setpoint",
   end["station"]["level"] < 0.5 and end["station"]["level"] > SEP["setpoint"])

# =========================== larger pore volume arm ========================
big = BASE.replace("reservoirVolume 1.0e4;", "reservoirVolume 1.0e5;")
ok("big-storage variant built", big != BASE)
rc, out = run_text(big)
ok("big-storage arm ran", rc == 0, f"rc={rc}")
res_big = dict(RES)
res_big["V"] = 1.0e5
frames_b, _ = check_case(out, res_big, ESP, "bigV")
ok("big-storage arm: depletion is ten times slower",
   frames_b[-1]["dep"]["pressure"] > frames[-1]["dep"]["pressure"] + 1e6)

# =========================== instant ESP step arm ==========================
inst = BASE.replace("speedTau 0.15;", "speedTau 0;")
ok("instant-speed variant built", inst != BASE)
rc, out = run_text(inst)
ok("instant-speed arm ran", rc == 0, f"rc={rc}")
esp_i = dict(ESP)
esp_i["tau"] = 0.0
frames_i, seen_i = check_case(out, RES, esp_i, "inst")
ok("instant-speed arm: speed is the exact step at the command time",
   all(abs(f["esp"][0] - (ESP["speed0"] if f["t"] < ESP["tCmd"]
                          else ESP["speedCmd"])) < 1e-12 for f in frames_i))
ok("lagged arm actually lagged (speed moved off both endpoints)",
   seen["speed_mid"] > 50)

# =========================== the no-depletion twin =========================
twin = BASE.replace("        reservoirVolume 1.0e4;\n"
                    "        compressibility 1.0e-12;\n", "")
ok("no-depletion twin built", twin != BASE)
rc, out_t = run_text(twin)
ok("no-depletion twin ran", rc == 0, f"rc={rc}")
ft = parse(out_t)
ok("no-depletion twin prints no reservoirDep line",
   " reservoirDep " not in out_t and all(f["dep"] is None for f in ft))
ok("no-depletion twin keeps the reservoir pressure constant",
   all(abs(f["res"]["dp"] - (RES["p0"] - f["nodes"]["BH"][0])) < 1e-2
       for f in ft)
   and ft[-1]["res"]["dp"] > frames[-1]["res"]["dp"] + 1e6,
   f"twin dp {ft[-1]['res']['dp']:.4g}")
ok("no-depletion twin still carries the same station and pump rows",
   all(f["station"] is not None and f["pump"] is not None for f in ft)
   and len(ft) == len(frames))

# =========================== the no-station twin ===========================
nost = BASE.replace(
    "station\n{\n    SEP\n    {\n        node WH;\n        area 1.0;\n"
    "        liquidOutlet { model level; setpoint 0.4; gain 0.02; max 0.004; }\n"
    "        gasOutlet { pressure 6.5e5; conductance 5.0e-9; }\n"
    "        highLevel 0.9;\n    }\n}\n", "")
ok("no-station variant built", nost != BASE)
rc, out_n = run_text(nost)
ok("no-station arm ran", rc == 0, f"rc={rc}")
fn = parse(out_n)
ok("no-station arm: station lines gone, coupling still runs",
   all(f["station"] is None for f in fn) and len(fn) == len(frames)
   and abs(fn[-1]["nodes"]["WH"][0] - frames[-1]["nodes"]["WH"][0]) > 1.0,
   f"p_WH {fn[-1]['nodes']['WH'][0]:.5g} vs "
   f"{frames[-1]['nodes']['WH'][0]:.5g}")

# =========================== loud refusals =================================
def refuse(name, text, needle):
    rc, out = run_text(text)
    ok(f"refuses {name}", rc != 0 and needle in out,
       f"rc={rc} needle={'hit' if needle in out else 'miss'}")


refuse("reservoirVolume without compressibility",
       BASE.replace("        compressibility 1.0e-12;\n", ""),
       "only one of the two")
refuse("compressibility without reservoirVolume",
       BASE.replace("        reservoirVolume 1.0e4;\n", ""),
       "only one of the two")
refuse("a non-positive reservoirVolume",
       BASE.replace("reservoirVolume 1.0e4;", "reservoirVolume 0;"),
       "reservoirVolume must be positive")
refuse("a non-positive compressibility",
       BASE.replace("compressibility 1.0e-12;", "compressibility -1e-12;"),
       "compressibility must be positive")

print()
if FAILS:
    print(f"{len(FAILS)} FAILED:")
    for f in FAILS:
        print("  -", f)
    sys.exit(1)
print("all well-coupling checks passed")
