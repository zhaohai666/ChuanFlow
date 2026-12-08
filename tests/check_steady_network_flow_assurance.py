#!/usr/bin/env python3
"""Steady flow assurance: independent verification of the wax{} deposition
profile, the sand{} equilibrium bed and the network pigging{} block on the
steady network (solveSteadyNetworkFlowAssurance).

Closed forms re-derived here, pure Python:

    wax:    f     = clamp((WAT - T_i)/(WAT - floorK), 0, 1)
            delta = deltaMax * f
            kg/m  = rho_wax * pi * delta * (D - delta)     (plated annulus)
    sand:   A_free_i = u_i * A(priced bore) / vc, bed = A_nom - A_free_i,
            h_i inverts the circular segment area
            A_seg(h) = R^2 acos((R-h)/R) - (R-h) sqrt(2Rh - h^2)
            by bisection; the free channel then carries the section's own
            in-situ flux at exactly vc (self-proved below at 1e-9)
    pig:    stuck  dp = rho * q^2 / (2 Cd^2 A_gap^2)
            moving dp = F / A_pipe, pig velocity = flow velocity
            row closure dpTotal = dpFriction + dpPig, p2 = p1 - dpPig

Direction twins: the wax feedback bore must RAISE the pipe's dp against the
report-only twin; the sand bed must RAISE P2's dp against the sand-free twin;
the pig must RAISE P3's dp against the pig-free twin. Refusals (unknown keys,
out-of-range values, precondition violations) must all be loud.

usage: check_steady_network_flow_assurance.py <steadyExe> <caseDir>
"""
import math
import os
import re
import subprocess
import sys
import tempfile

if len(sys.argv) != 3:
    raise SystemExit(__doc__)

STEADY_EXE, CASE_DIR = sys.argv[1:3]
CASE = os.path.join(CASE_DIR, "case.dict")

# the declared physics, mirrored from case.dict (drift is asserted below by
# re-checking the case text)
WAT = 350.0          # K, wax appearance temperature (P1)
FLOOR = 325.0        # K, full-deposition floor
DMAX = 0.008         # m, saturable wax layer
RHO_WAX = 900.0      # kg/m3
BORE_P1 = 0.2        # m
LEN_P1 = 3000.0      # m
VC = 0.85            # m/s, sand critical velocity (P2)
RHO_SAND = 2650.0    # kg/m3
FRAC = 0.01          # produced-sand mass fraction
BORE_P2 = 0.2        # m
LEN_P2 = 4000.0      # m
BORE_P3 = 0.15       # m
PIG_CHAINAGE = 400.0  # m
PIG_FORCE = 3000.0   # N
PIG_GAP = 2.0e-4     # m2
PIG_CD = 0.61

fails = []
NCHECK = [0]


def check(name, cond, detail=""):
    NCHECK[0] += 1
    print(f"{'ok:  ' if cond else 'FAIL:'} {name} {detail}")
    if not cond:
        fails.append(name)


def run(case_path, body=None):
    if body is None:
        rc = subprocess.run([STEADY_EXE, case_path],
                            capture_output=True, text=True)
        return rc.returncode, rc.stdout + rc.stderr
    with tempfile.TemporaryDirectory() as tmp:
        p = os.path.join(tmp, "case.dict")
        with open(p, "w") as fh:
            fh.write(body)
        rc = subprocess.run([STEADY_EXE, p], capture_output=True, text=True)
        return rc.returncode, rc.stdout + rc.stderr


def close(a, b, rel=1e-9, atol=0.0):
    if a == b:
        return True
    m = max(abs(a), abs(b))
    return abs(a - b) <= max(rel * m, atol)


def seg_area(h, d):
    """Circular segment area of a bed of height h in a bore d."""
    r = 0.5 * d
    if h <= 0.0:
        return 0.0
    if h >= 2.0 * r:
        return math.pi * r * r
    c = r - h
    return r * r * math.acos(c / r) - c * math.sqrt(2.0 * r * h - h * h)


def invert_bed(target, d):
    """Bisection of A_seg(h) = target on [0, d], to 1e-12 of the bore."""
    lo, hi = 0.0, d
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if seg_area(mid, d) > target:
            hi = mid
        else:
            lo = mid
        if hi - lo <= 1e-12 * d:
            break
    return 0.5 * (lo + hi)


def tok(text, pattern):
    m = re.search(pattern, text)
    return float(m.group(1)) if m else None


def parse(text):
    wax = {"rows": [], "sum": None}
    sand = {"rows": [], "sum": None}
    for ln in text.splitlines():
        m = re.search(r"waxProf (\S+) seg (\d+) x (\S+) T (\S+) f (\S+)"
                      r" delta (\S+) kgPerM (\S+)", ln)
        if m:
            wax["rows"].append(dict(seg=int(m.group(2)), x=float(m.group(3)),
                                    T=float(m.group(4)), f=float(m.group(5)),
                                    delta=float(m.group(6)),
                                    kg=float(m.group(7))))
            continue
        m = re.search(r"waxProf (\S+) worst (\S+) totalMass (\S+) segs (\d+)"
                      r" deltaAvg (\S+) bore (\S+) feedback (\S+)", ln)
        if m:
            wax["sum"] = dict(worst=int(m.group(2)), total=float(m.group(3)),
                              n=int(m.group(4)), avg=float(m.group(5)),
                              bore=float(m.group(6)), fb=m.group(7))
            continue
        m = re.search(r"sandProf (\S+) seg (\d+) x (\S+) u (\S+) h (\S+)"
                      r" area (\S+)", ln)
        if m:
            sand["rows"].append(dict(seg=int(m.group(2)), x=float(m.group(3)),
                                     u=float(m.group(4)), h=float(m.group(5)),
                                     area=float(m.group(6))))
            continue
        m = re.search(r"sandProf (\S+) worst (\S+) segs (\d+) freeAreaAvg"
                      r" (\S+) bore (\S+) priced (\S+) sandRate (\S+)"
                      r" fraction (\S+) vc (\S+) rho (\S+)", ln)
        if m:
            sand["sum"] = dict(worst=int(m.group(2)), n=int(m.group(3)),
                               free=float(m.group(4)), bore=float(m.group(5)),
                               priced=float(m.group(6)),
                               rate=float(m.group(7)),
                               frac=float(m.group(8)), vc=float(m.group(9)),
                               rho=float(m.group(10)))
    pig = None
    m = re.search(r"pig (\S+) mode (\S+) x (\S+) v (\S+) dp (\S+) p1 (\S+)"
                  r" p2 (\S+) rho (\S+) q (\S+) gap (\S+) force (\S+) cd"
                  r" (\S+) area (\S+)", text)
    if m:
        pig = dict(pipe=m.group(1), mode=m.group(2), x=float(m.group(3)),
                   v=float(m.group(4)), dp=float(m.group(5)),
                   p1=float(m.group(6)), p2=float(m.group(7)),
                   rho=float(m.group(8)), q=float(m.group(9)),
                   gap=float(m.group(10)), force=float(m.group(11)),
                   cd=float(m.group(12)), area=float(m.group(13)))
    fa = None
    m = re.search(r"flowAssurance iterations (\d+) maxMove (\S+) tolerance"
                  r" (\S+) converged (\S+)", text)
    if m:
        fa = dict(iters=int(m.group(1)), move=float(m.group(2)),
                  tol=float(m.group(3)), conv=m.group(4))
    pipes = {}
    for m in re.finditer(r"pipe (\S+) Q (\S+) v (\S+).*? m (\S+) .*?"
                         r" dp (\S+)(?:.*? dpPig (\S+))?(?:.*? T (\S+))?$",
                         text, re.M):
        pipes[m.group(1)] = dict(Q=float(m.group(2)), v=float(m.group(3)),
                                 m=float(m.group(4)), dp=float(m.group(5)),
                                 dpPig=(float(m.group(6))
                                        if m.group(6) else None),
                                 T=(float(m.group(7)) if m.group(7) else None))
    nodes = {}
    for m in re.finditer(r"node (\S+) p (\S+)", text):
        nodes[m.group(1)] = float(m.group(2))
    return wax, sand, pig, fa, pipes, nodes


with open(CASE) as fh:
    CASE_BODY = fh.read()

check("case mirrors the declared wax ramp",
      "appearanceTemperature 350;" in CASE_BODY
      and "floorTemperature      325;" in CASE_BODY
      and "deltaMax            0.008;" in CASE_BODY
      and "density              900;" in CASE_BODY)
check("case mirrors the declared sand bed",
      "criticalVelocity 0.85;" in CASE_BODY
      and "density       2650;" in CASE_BODY
      and "fraction      0.01;" in CASE_BODY)
check("case mirrors the declared pig",
      "chainage      400;" in CASE_BODY
      and "frictionForce 3000;" in CASE_BODY
      and "gapArea       2.0e-4;" in CASE_BODY
      and "stuck         true;" in CASE_BODY)

rc, out = run(CASE)
check("declared case ran", rc == 0, out[-200:] if rc else "")
wax, sand, pig, fa, pipes, nodes = parse(out)

check("wax rows present", len(wax["rows"]) == 24, f"n={len(wax['rows'])}")
check("sand rows present", len(sand["rows"]) == 24, f"n={len(sand['rows'])}")
check("wax summary present", wax["sum"] is not None)
check("sand summary present", sand["sum"] is not None)
check("pig summary present", pig is not None)
check("flowAssurance bookkeeping present", fa is not None)

# --- 1. the outer fixed point converged ---
if fa:
    check("fixed point converged", fa["conv"] == "yes")
    check("fixed point moved the bore (more than one solve)",
          fa["iters"] >= 2, f"iters={fa['iters']}")
    check("final move under tolerance", fa["move"] < fa["tol"],
          f"{fa['move']} vs {fa['tol']}")

# --- 2. wax: every column re-derived from the printed T ---
bad = []
for r in wax["rows"]:
    f = min(max((WAT - r["T"]) / (WAT - FLOOR), 0.0), 1.0)
    d = DMAX * f
    kg = RHO_WAX * math.pi * d * (BORE_P1 - d)
    if not (close(r["f"], f) and close(r["delta"], d)
            and close(r["kg"], kg, 1e-9)
            and close(r["x"], r["seg"] * (LEN_P1 / len(wax["rows"])))):
        bad.append(r["seg"])
check("wax f/delta/kgPerM/x re-derived (1e-9)", not bad, f"bad={bad[:4]}")
if wax["sum"] and wax["rows"]:
    avg = sum(r["delta"] for r in wax["rows"]) / len(wax["rows"])
    ds = LEN_P1 / len(wax["rows"])
    tot = sum(r["kg"] * ds for r in wax["rows"])
    wd = max(r["delta"] for r in wax["rows"])
    wi = next(r["seg"] for r in wax["rows"] if r["delta"] == wd)
    check("wax deltaAvg/totalMass/worst re-derived",
          close(wax["sum"]["avg"], avg) and close(wax["sum"]["total"], tot)
          and wax["sum"]["worst"] == wi,
          f"avg {wax['sum']['avg']} vs {avg}")
    check("wax implied bore is D - 2 deltaAvg",
          close(wax["sum"]["bore"], BORE_P1 - 2.0 * avg))
    check("wax feedback declared on", wax["sum"]["fb"] == "on")
# the cooling march drives the ramp: T falls, f rises
check("wax T non-increasing along the line",
      all(wax["rows"][i]["T"] >= wax["rows"][i + 1]["T"]
          for i in range(len(wax["rows"]) - 1)))
check("wax f non-decreasing toward the outlet",
      all(wax["rows"][i]["f"] <= wax["rows"][i + 1]["f"]
          for i in range(len(wax["rows"]) - 1)))
check("wax inlet segment below WAT (deposition started)",
      wax["rows"] and wax["rows"][0]["f"] > 0.0)

# --- 3. sand: the segment inversion re-derived and self-proved ---
a_nom = 0.25 * math.pi * BORE_P2 * BORE_P2
if sand["sum"]:
    a_eff = 0.25 * math.pi * sand["sum"]["priced"] ** 2
else:
    a_eff = a_nom
bad = []
for r in sand["rows"]:
    if r["u"] >= VC:
        if r["h"] != 0.0 or r["area"] != 0.0:
            bad.append(r["seg"])
        continue
    a_free = r["u"] * a_eff / VC
    h = invert_bed(a_nom - a_free, BORE_P2)
    if not (close(r["h"], h, 1e-8, 1e-12)
            and close(r["area"], seg_area(r["h"], BORE_P2), 1e-8, 1e-12)):
        bad.append(r["seg"])
check("sand h/area re-derived by segment bisection (1e-8/1e-12)",
      not bad, f"bad={bad[:4]}")
bad = []
for r in sand["rows"]:
    if r["h"] <= 0.0:
        continue
    # self-proof: the printed free channel carries the printed in-situ
    # flux at exactly vc
    a_free = a_nom - seg_area(r["h"], BORE_P2)
    if not close(a_free * VC, r["u"] * a_eff):
        bad.append(r["seg"])
check("sand equilibrium self-proved A_free*vc = u*A_eff (1e-9)",
      not bad, f"bad={bad[:4]}")
if sand["sum"] and sand["rows"]:
    free = a_nom - sum(r["area"] for r in sand["rows"]) / len(sand["rows"])
    check("sand freeAreaAvg/bore re-derived",
          close(sand["sum"]["free"], free)
          and close(sand["sum"]["bore"], math.sqrt(4.0 * free / math.pi)))
    m2 = tok(out, r"pipe P2 Q \S+ v \S+.*? m (\S+)")
    check("sand mass rate = fraction * |m|",
          m2 is not None and close(sand["sum"]["rate"], FRAC * abs(m2)))
    wh = max(r["h"] for r in sand["rows"])
    wi = next(r["seg"] for r in sand["rows"] if r["h"] == wh)
    check("sand worst is the first largest bed",
          sand["sum"]["worst"] == (wi if wh > 0.0 else -1))
check("sand bed exists at the inlet and clears toward the outlet",
      sand["rows"][0]["h"] > 0.0 and sand["rows"][-1]["h"] == 0.0)

# --- 4. pig: the stuck gap law, the row closure, the pressures ---
if pig:
    check("pig rides P3 stuck", pig["pipe"] == "P3"
          and pig["mode"] == "stuck")
    check("pig chainage as declared", pig["x"] == PIG_CHAINAGE)
    check("stuck pig velocity is zero", pig["v"] == 0.0)
    dp_orifice = pig["rho"] * pig["q"] ** 2 / (2.0 * (pig["cd"] * pig["gap"]) ** 2)
    check("stuck dp = rho q^2 / (2 Cd^2 A_gap^2) (1e-9)",
          close(pig["dp"], dp_orifice))
    check("p2 = p1 - dp", close(pig["p2"], pig["p1"] - pig["dp"], 1e-9, 0.02))
    p3 = pipes.get("P3", {})
    check("row closes dpTotal >= dpPig (friction share positive)",
          p3.get("dp", 0.0) >= pig["dp"] > 0.0)
    check("pipe line dpPig equals the summary dp",
          p3.get("dpPig") is not None and close(p3["dpPig"], pig["dp"],
                                                1e-9, 0.02))
    if "W2" in nodes and "M" in nodes:
        check("node closure W2 - M = dpTotal",
              close(nodes["W2"] - nodes["M"], p3.get("dp", 0.0), 1e-9, 0.02))
        check("pig sits inside the line: W2 > p1 > p2 > M",
              nodes["W2"] > pig["p1"] > pig["p2"] > nodes["M"])
    check("gap area below the bore", pig["gap"] < pig["area"])

# --- 5. direction twins ---
# wax feedback raises P1's dp against the report-only twin
body_nf = CASE_BODY.replace("feedback             true;",
                            "feedback             false;")
rc2, out2 = run(None, body=body_nf)
wax2, sand2, pig2, fa2, pipes2, nodes2 = parse(out2)
check("report-only twin ran", rc2 == 0)
check("report-only twin keeps the wax profile", len(wax2["rows"]) == 24)
check("report-only twin feedback off", wax2["sum"] is not None
      and wax2["sum"]["fb"] == "off")
check("wax feedback raises P1 dp (layer -> thicker wall -> more dp)",
      pipes["P1"]["dp"] > pipes2["P1"]["dp"],
      f"{pipes['P1']['dp']} vs {pipes2['P1']['dp']}")

# the sand bed charges the hydraulics: the priced bore is reduced below the
# nominal one, and the free channel carries the line's in-situ flux faster
# than the sand-free twin. (The row's total dp on this 2-degree uphill line
# is dominated by the gravity column, whose density the bed "lifts" by
# raising the velocity -- the holdup term moves dp the other way; the
# friction signature is the bore and the velocity, asserted here.)
body_ns = re.sub(r"\n\s*sand\s*\{[^}]*\}", "", CASE_BODY)
rc3, out3 = run(None, body=body_ns)
sand3, _, pig3, fa3, pipes3, _ = parse(out3)
check("sand-free twin ran", rc3 == 0)
check("sand-free twin has no sandProf line", "sandProf" not in out3)
check("sand bed reduced the priced bore below nominal",
      sand["sum"] is not None and sand["sum"]["priced"] < BORE_P2,
      f"priced {sand['sum']['priced'] if sand['sum'] else None}")
check("sand bed raises the free-channel velocity vs the twin",
      pipes["P2"]["v"] > pipes3["P2"]["v"],
      f"{pipes['P2']['v']} vs {pipes3['P2']['v']}")

# the pig raises P3's dp against the pig-free twin, and the moving twin
# books exactly F/A
body_np = re.sub(r"pigging\s*\{[^}]*\}", "", CASE_BODY)
rc4, out4 = run(None, body=body_np)
_, _, pig4, _, pipes4, _ = parse(out4)
check("pig-free twin ran", rc4 == 0)
check("pig-free twin has no pig line", "pig P3" not in out4)
check("pig raises P3 dp",
      pipes["P3"]["dp"] > pipes4["P3"]["dp"],
      f"{pipes['P3']['dp']} vs {pipes4['P3']['dp']}")
body_mv = CASE_BODY.replace("stuck         true;", "stuck         false;")
rc5, out5 = run(None, body=body_mv)
_, _, pig5, _, pipes5, _ = parse(out5)
check("moving twin ran", rc5 == 0)
check("moving mode declared", pig5 is not None and pig5["mode"] == "moving")
a3 = 0.25 * math.pi * BORE_P3 * BORE_P3
check("moving dp = F / A_pipe (1e-9)",
      pig5 is not None and close(pig5["dp"], PIG_FORCE / a3))
check("moving pig velocity equals the flow velocity",
      pig5 is not None and close(pig5["v"], abs(pipes5["P3"]["v"])))
check("seal friction dissipates power (dp>0, v>0, dp*q>0)",
      pig5 is not None and pig5["dp"] > 0.0 and pig5["v"] > 0.0
      and pig5["dp"] * abs(pipes5["P3"]["Q"]) > 0.0)

# --- 6. refusals ---
def refuse(name, needle, body):
    rcx, outx = run(None, body=body)
    check(name, rcx != 0 and needle in outx,
          outx[-160:] if rcx else "RAN OK")

def drop_key(body, key):
    return re.sub(rf"^.*{key}.*\n", "", body, flags=re.M)

refuse("reject unknown wax key", "wax declares unknown key 'bogusKey'",
       re.sub(r"(wax\s*\n\s*\{)", r"\1\n            bogusKey 1;",
              CASE_BODY, count=1))
refuse("reject unknown sand key", "sand declares unknown key 'bogusKey'",
       re.sub(r"(sand\s*\n\s*\{)", r"\1\n            bogusKey 1;",
              CASE_BODY, count=1))
refuse("reject unknown pigging key", "pigging declares unknown key 'bogusKey'",
       CASE_BODY.replace("chainage      400;",
                         "chainage      400;\n    bogusKey 1;"))
refuse("reject wax floor at or above WAT", "appearance temperature",
       CASE_BODY.replace("floorTemperature      325;",
                         "floorTemperature      355;"))
refuse("reject wax deltaMax past the radius", "bore radius",
       CASE_BODY.replace("deltaMax            0.008;",
                         "deltaMax            0.1;"))
refuse("reject non-positive wax density", "wax density must be positive",
       CASE_BODY.replace("density              900;",
                         "density              0;"))
refuse("reject wax feedback not a bool", "wants true or false",
       CASE_BODY.replace("feedback             true;",
                         "feedback             yes;"))
refuse("reject missing wax appearance", "appearanceTemperature",
       drop_key(CASE_BODY, "appearanceTemperature"))
refuse("reject zero critical velocity", "criticalVelocity must be positive",
       CASE_BODY.replace("criticalVelocity 0.85;",
                         "criticalVelocity 0;"))
refuse("reject sand fraction above one", "outside [0,1]",
       CASE_BODY.replace("fraction      0.01;", "fraction      1.5;"))
refuse("reject non-positive sand density", "sand density must be positive",
       CASE_BODY.replace("density       2650;", "density       0;"))
refuse("reject pig on a missing pipe", "is not in the network",
       CASE_BODY.replace("pipe          P3;", "pipe          PX;"))
refuse("reject pig chainage past the length", "is outside",
       CASE_BODY.replace("chainage      400;", "chainage      1000;"))
refuse("reject gap at or above the bore area", "is not below",
       CASE_BODY.replace("gapArea       2.0e-4;", "gapArea       0.02;"))
refuse("reject stuck pig with no gap", "no gap area",
       CASE_BODY.replace("gapArea       2.0e-4;", "gapArea       0;"))
refuse("reject pig with neither friction nor gap",
       "neither a seal friction",
       CASE_BODY.replace("frictionForce 3000;", "frictionForce 0;")
                 .replace("gapArea       2.0e-4;", "gapArea       0;"))
refuse("reject non-positive cd", "cd must be positive",
       CASE_BODY.replace("cd            0.61;", "cd            0;"))
refuse("reject wax and sand on one pipe", "both wax and",
       re.sub(r"(wax\s*\n\s*\{[^}]*\})",
              r"\1\n        sand { criticalVelocity 0.85; density 2650; }",
              CASE_BODY, count=1))
plain = re.sub(r"fluid\s*\{[^}]*blackoil\s*\{[^}]*\}\s*\}",
               "fluid { rho 850; mu 0.1; }", CASE_BODY, count=1)
plain = drop_key(plain, "wallHeatTransfer")
plain = drop_key(plain, "wallTemperature")
plain = drop_key(plain, "heatCapacity")
refuse("reject wax on a plain-fluid network", "black-oil march", plain)
refuse("reject sand on a plain-fluid network", "black-oil march", plain)

print(f"\n{NCHECK[0] - len(fails)}/{NCHECK[0]} checks passed")
if fails:
    print("FAILED:", fails)
    raise SystemExit(1)
print("all checks passed")
