#!/usr/bin/env python3
"""5.475 (G1): OLGA "Jet pump" output group honest single-phase subset.

The OLGA Jet pump group names 25 variables. The constant-area momentum card
(jetPumpSolve / the network jetPump row) can state 15 of them without a
separate line geometry or a compressible critical-flow model:
    GPOWER, GSUCTION, GDIFFUSER, PPOWERIN, PPOWEROUT, PDIFFUSEROUT,
    DPPOWER, DPMIXTUBE, UTHROAT, USUCTIONIN, flowRatio, headRatio,
    efficiency, ICPOWER, ICSUCTION
The remaining 10 (PDIFFUSERIN, PSUCTIONIN/OUT, DPSUCTION, DPDIFFUSER,
UCPOWER/UCSUCTION, GCPOWER/GCSUCTION, UDIFFUSERIN/OUT, UPOWERIN/OUT,
USUCTIONOUT) are recorded boundaries, not fakes.

The app prints one `jetPumpOut <name> GPOWER ... ICSUCTION 0` line per jet
pump, a distinct first word so the pre-existing `jet` / `jetPump` lines stay
byte-identical. A case with no jet pump prints none.

usage: check_kernel_jet_pump_out.py <chflow-1d-steady> <chflow-1d-point-elements> <case_steady> <case_point> <case_plain>
"""
import os
import subprocess
import sys
import tempfile

if len(sys.argv) != 6:
    raise SystemExit(__doc__)

STEADY, POINT, CASE_STEADY, CASE_POINT, CASE_PLAIN = sys.argv[1:6]
checks = []


def check(name, ok, note=""):
    checks.append((name, bool(ok), note))


def run(exe, path):
    return subprocess.run([exe, path], capture_output=True, text=True)


def toks_of(line):
    return line.replace("[chflow]", "").split()


def kv_from(toks, start=0):
    d = {}
    i = start
    while i + 1 < len(toks):
        k = toks[i]
        v = toks[i + 1]
        try:
            d[k] = float(v)
        except ValueError:
            d[k] = v
            # a non-numeric value consumes only one token
            i += 1
            continue
        i += 2
    return d


def find_line(stdout, first, name=None):
    for raw in stdout.splitlines():
        t = toks_of(raw)
        if not t or t[0] != first:
            continue
        if name is None or (len(t) > 1 and t[1] == name):
            return t
    return None


def find_lines(stdout, first):
    out = []
    for raw in stdout.splitlines():
        t = toks_of(raw)
        if t and t[0] == first:
            out.append(t)
    return out


def near(a, b, tol=1e-9):
    return abs(a - b) <= tol * max(1.0, abs(a), abs(b))


RHO = 850.0
AN = 1.0e-4
AT = 4.0e-4

# ---------------------------------------------------------------- steady network
st = run(STEADY, CASE_STEADY)
check("steady jet case converges", st.returncode == 0 and "steady solved" in st.stdout,
      st.stderr[-200:] + st.stdout[-200:])
jout_lines = find_lines(st.stdout, "jetPumpOut")
check("steady: exactly one jetPumpOut line for the one jet pipe",
      len(jout_lines) == 1 and jout_lines[0][1] == "J1",
      f"{len(jout_lines)}")
jet_toks = find_line(st.stdout, "jet", "J1")
check("pre-existing `jet` line unchanged (still printed)",
      jet_toks is not None and "state" in jet_toks and "PUMPING" in jet_toks)
if jout_lines and jet_toks is not None:
    j = kv_from(jout_lines[0], 2)
    jet = kv_from(jet_toks, 2)
    pipe = find_line(st.stdout, "pipe", "J1")
    Q = kv_from(pipe, 2)["Q"] if pipe else float("nan")
    qn = jet["qn"]
    qs = jet["qs"]
    vn = jet["vn"]
    rise = jet["rise"]
    supply = jet["supply"]
    p_s = 1.0e5  # Suction node pressure in the case
    p_d = p_s + rise
    check("steady GPOWER = rho*qn", near(j["GPOWER"], RHO * qn), f"{j['GPOWER']} vs {RHO*qn}")
    check("steady GSUCTION = rho*qs", near(j["GSUCTION"], RHO * qs), f"{j['GSUCTION']} vs {RHO*qs}")
    check("steady GDIFFUSER = GPOWER + GSUCTION = rho*Q",
          near(j["GDIFFUSER"], j["GPOWER"] + j["GSUCTION"])
          and near(j["GDIFFUSER"], RHO * Q), f"{j['GDIFFUSER']} vs {RHO*Q}")
    check("steady PPOWERIN = nozzle supply pressure", near(j["PPOWERIN"], supply))
    check("steady PPOWEROUT = suction chamber pressure", near(j["PPOWEROUT"], p_s))
    check("steady PDIFFUSEROUT = p_s + rise", near(j["PDIFFUSEROUT"], p_d))
    check("steady DPPOWER = PPOWERIN - PPOWEROUT = rho*vn^2/2",
          near(j["DPPOWER"], j["PPOWERIN"] - j["PPOWEROUT"])
          and near(j["DPPOWER"], 0.5 * RHO * vn * vn))
    check("steady DPMIXTUBE = PDIFFUSEROUT - PPOWEROUT = rise",
          near(j["DPMIXTUBE"], j["PDIFFUSEROUT"] - j["PPOWEROUT"])
          and near(j["DPMIXTUBE"], rise))
    check("steady UTHROAT = (qn+qs)/At", near(j["UTHROAT"], (qn + qs) / AT))
    check("steady USUCTIONIN = qs/(At-An)", near(j["USUCTIONIN"], qs / (AT - AN)))
    check("steady flowRatio = r", near(j["flowRatio"], jet["r"]))
    check("steady efficiency = r * headRatio",
          near(j["efficiency"], j["flowRatio"] * j["headRatio"]))
    check("steady critical flags both 0 (no critical-flow model)",
          j["ICPOWER"] == 0 and j["ICSUCTION"] == 0)

# ---------------------------------------------------------------- point elements
pt = run(POINT, CASE_POINT)
check("point-elements far case runs", pt.returncode == 0, pt.stderr[-200:])
plines = find_lines(pt.stdout, "jetPump")
olines = find_lines(pt.stdout, "jetPumpOut")
check("point-elements: one jetPumpOut line per declared jet pump",
      len(olines) == len(plines) == 5, f"{len(olines)} vs {len(plines)}")
by_name = {t[1]: kv_from(t, 2) for t in plines}
out_by_name = {t[1]: kv_from(t, 2) for t in olines}
for name, sol in by_name.items():
    o = out_by_name.get(name)
    if o is None:
        check(f"point {name}: has jetPumpOut", False)
        continue
    qn = sol["qn"]; qs = sol["qs"]; ps = sol["ps"]; pd = sol["pd"]
    check(f"point {name}: GPOWER = rho*qn", near(o["GPOWER"], RHO * qn))
    check(f"point {name}: GSUCTION = rho*qs", near(o["GSUCTION"], RHO * qs))
    check(f"point {name}: GDIFFUSER = sum", near(o["GDIFFUSER"], o["GPOWER"] + o["GSUCTION"])
          and near(o["GDIFFUSER"], RHO * (qn + qs)))
    check(f"point {name}: PPOWERIN/OUT = psupply/ps",
          near(o["PPOWERIN"], sol["psupply"]) and near(o["PPOWEROUT"], ps))
    check(f"point {name}: PDIFFUSEROUT = pd", near(o["PDIFFUSEROUT"], pd))
    check(f"point {name}: DPPOWER = PPOWERIN-PPOWEROUT", near(o["DPPOWER"], o["PPOWERIN"] - o["PPOWEROUT"]))
    check(f"point {name}: DPMIXTUBE = pd-ps", near(o["DPMIXTUBE"], pd - ps))
    check(f"point {name}: UTHROAT = v3", near(o["UTHROAT"], sol["v3"]))
    check(f"point {name}: USUCTIONIN = qs/(At-An)", near(o["USUCTIONIN"], qs / (AT - AN)))
    check(f"point {name}: flowRatio/headRatio/efficiency echo the card",
          near(o["flowRatio"], sol["r"]) and near(o["headRatio"], sol["N"])
          and near(o["efficiency"], sol["eff"]))
    check(f"point {name}: ICPOWER=ICSUCTION=0", o["ICPOWER"] == 0 and o["ICSUCTION"] == 0)

# ---------------------------------------------------------------- no jet pump
pl = run(STEADY, CASE_PLAIN)
check("steady no-jet case converges and prints no jetPumpOut",
      pl.returncode == 0 and "jetPumpOut" not in pl.stdout, pl.stderr[-200:])
check("steady no-jet case also has no jet line", " jet " not in pl.stdout)

# ---------------------------------------------------------------- refusal
bad = """
jetPumps { B1 { rho 850; nozzleArea 0; throatArea 4e-4; throatLength 0;
                frictionFactor 0; motiveRate 2e-3; suctionPressure 2e6;
                dischargePressure 2.05e6; } }
"""
with tempfile.TemporaryDirectory() as tmp:
    p = os.path.join(tmp, "bad.dict")
    open(p, "w").write(bad)
    br = run(POINT, p)
check("zero nozzle area is refused loudly",
      br.returncode != 0 and "nozzle area" in (br.stderr + br.stdout).lower(),
      br.stderr[-200:])

# report
bad = [(n, note) for n, ok, note in checks if not ok]
for n, ok, note in checks:
    if not ok:
        print("FAIL", n, note)
print(f"jetPumpOut: {sum(1 for _, ok, _ in checks if ok)}/{len(checks)} checks passed")
if bad:
    sys.exit(1)
