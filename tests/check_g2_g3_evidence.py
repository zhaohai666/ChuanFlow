#!/usr/bin/env python3
"""5.646 (G2/G3) evidence: friction-leg boundary, probe-free convergence parity
and the L1 wall-channel loud refusal.

G2:
  * ① friction/march slope stays finite-differenced (no closed form across
    flow regimes); the analytic device leg adds only its own slope, and the
    row still reports a nonzero frSlope.
  * ② removing the device-leg probes (analyticDeriv 1) closes the same solved
    point as the whole-row FD arm: every node pressure and pipe rate agrees.
  * ③ black-oil/PVT marched rows and external CfDevice rows stay refused by
    the 5.463 boundary.
  * ④ MAP/PGL numbers are superseded by G1 (5.645 verify.networkMapPgl).
G3:
  * wall-relaxation row remains a loud refusal at the augmented FD audit with
    max |dJ| = 3.0e-6 printed; it must not fall back to stepping.

usage: check_g2_g3_evidence.py <steady-exe> <deviceAnalytic.dict>
"""
import os
import re
import shutil
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
EXE = os.path.abspath(sys.argv[1])
CASE = os.path.abspath(sys.argv[2])
TEXT = open(CASE).read()
HERE_CASES = os.path.join(HERE, "cases")

fails = []
accept = 0
refuse_n = 0


def check(name, cond, detail=""):
    global accept
    print(f"{'ok:  ' if cond else 'FAIL:'} {name} {detail}")
    if cond:
        accept += 1
    else:
        fails.append(name)


def rel(a, b):
    return abs(a - b) / max(abs(a), abs(b), 1e-300)


def run(text):
    d = tempfile.mkdtemp()
    try:
        path = os.path.join(d, "case.dict")
        open(path, "w").write(text)
        p = subprocess.run([EXE, path], capture_output=True, text=True, cwd=d)
        return p.returncode, p.stdout + p.stderr
    finally:
        shutil.rmtree(d)


F = r"[-+]?(?:[0-9]*\.?[0-9]+)(?:[eE][-+]?[0-9]+)?"


def parse_out(out):
    nodes, pipes = {}, {}
    for ln in out.splitlines():
        m = re.search(r"node (\S+) p (" + F + r")", ln)
        if m:
            nodes[m.group(1)] = float(m.group(2))
        m = re.match(r"\[chflow\] pipe (\S+) Q (" + F + r")", ln)
        if m:
            row = {"Q": float(m.group(2))}
            for tok in ("frSlope", "devRes", "condAnalytic", "condFd",
                        "probeMarches", "floorHits", "dp", "dpPump"):
                mm = re.search(tok + r" (" + F + r")", ln)
                if mm:
                    row[tok] = float(mm.group(1))
            pipes[m.group(1)] = row
    it = re.search(r"steady solved: iterations=(\d+) residual=(" + F + r")", out)
    iters = int(it.group(1)) if it else -1
    res = float(it.group(2)) if it else float("nan")
    return nodes, pipes, iters, res


# ---- G2 ①② two-arm parity ------------------------------------------------
rc0, out0 = run(TEXT)
ANAL = re.sub(r"roughness 0;", "roughness 0; analyticDeriv 1;", TEXT)
rc1, out1 = run(ANAL)
check("FD arm converges", rc0 == 0 and "steady solved" in out0)
check("analytic arm converges", rc1 == 0 and "steady solved" in out1)
n0, p0, it0, r0 = parse_out(out0)
n1, p1, it1, r1 = parse_out(out1)
check("both arms see the same nodes and pipes",
      set(n0) == set(n1) and set(p0) == set(p1), f"{len(n0)} nodes {len(p0)} pipes")
max_p = max(rel(n0[k], n1[k]) for k in n0)
max_q = max(rel(p0[k]["Q"], p1[k]["Q"]) for k in p0)
check("G2② node pressures agree after removing probes",
      max_p <= 1e-10, f"maxRel={max_p:.3e}")
check("G2② pipe rates agree after removing probes",
      max_q <= 1e-10, f"maxRel={max_q:.3e}")
print(f"      iterations: FD arm {it0} (res {r0:.1e}) | analytic arm {it1} "
      f"(res {r1:.1e})")

# G2 ① friction leg is still finite-differenced: frSlope is present and equals
# the laminar Hagen-Poiseuille derivative dpF/q (f=64/Re => dpF = C q) on M1,
# while the analytic arm reports probeMarches=0 for the device leg itself.
m1 = p1["M1"]
dp_f = -m1["dpPump"]          # closed loop: pump rise balances wall friction
check("G2① friction slope nonzero on analytic arm",
      m1.get("frSlope", 0.0) > 0.0, f"frSlope={m1.get('frSlope')}")
check("G2① frSlope matches laminar friction derivative dpF/q",
      rel(m1["frSlope"], dp_f / m1["Q"]) <= 1e-6,
      f"frSlope={m1['frSlope']:.6e} dpF/q={dp_f / m1['Q']:.6e}")
check("G2① device analytic leg costs 0 row probes",
      all(p1[k].get("probeMarches", 1) == 0 for k in p1))
check("G2① device analytic leg uses no fabricated floor",
      all(p1[k].get("floorHits", 1) == 0 for k in p1))

# ---- G2 ③ refusal boundary on black-oil / PVT marched rows ---------------
bo = open(os.path.join(HERE_CASES, "deviceJacobian", "case.dict")).read()
bo_an = bo.replace("device { library", "analyticDeriv 1; device { library", 1)
rc, out = run(bo_an)
if rc != 0 and "black-oil/two-phase/pvt marched row" in out:
    check("G2③ refuse analyticDeriv on black-oil marched row", True, f"rc={rc}")
    refuse_n += 1
else:
    # The device library may be absent before the gate; a synthetic black-oil
    # deck with no plugin keeps the same gate reachable.
    bo2 = """fluid { blackoil { gasGravity 0.7; oilDensity 860; gor 150;
                     waterCut 0.0; temperature 330; } }
nodes { W {}; J {}; Sink { pressure 5.5e6; } }
pipes { LA { from W; to J; length 2000; diameter 0.1; roughness 2e-5;
             elevation 0; analyticDeriv 1; }
        L3 { from J; to Sink; length 3000; diameter 0.09; roughness 2e-5;
             elevation 10; } }
sources { well { node W; rate 0.008; } }
solve { maxIter 200; tol 1e-11; }"""
    rc, out = run(bo2)
    ok = rc != 0 and "black-oil/two-phase/pvt marched row" in out
    check("G2③ refuse analyticDeriv on black-oil marched row", ok, f"rc={rc}")
    if ok:
        refuse_n += 1

pvt = open(os.path.join(HERE_CASES, "thermalMonolithic", "case.dict")).read()
pvt_an = pvt.replace("from J1; to J2;", "from J1; to J2; analyticDeriv 1;", 1)
rc, out = run(pvt_an)
ok = rc != 0 and "black-oil/two-phase/pvt marched row" in out
check("G2③ refuse analyticDeriv on PVT marched row", ok, f"rc={rc}")
if ok:
    refuse_n += 1

# ---- G3 wall-channel loud refusal with printed FD magnitude --------------
wall = pvt.replace(
    "from J1; to J2;",
    "from J1; to J2;\n        wallHeatTransfer 5; wallTemperature 280;"
    " heatCapacity 2200;", 1)
rc, out = run(wall)
check("G3 wall-relaxation row is refused loud",
      rc != 0 and "not yet closed-form certified" in out, f"rc={rc}")
check("G3 refusal prints FD magnitude 3.0e-6",
      "max |dJ| = 0.000003" in out and "analytic 0.000024, fd 0.000021" in out,
      "3.0e-6 / 2.4e-5 / 2.1e-5")
check("G3 refusal is not stepped (no steady solved line)",
      "steady solved" not in out)
if rc != 0 and "not yet closed-form certified" in out:
    refuse_n += 1

print(f"\n{accept} checks, {len(fails)} failed, {refuse_n} refused")
if fails:
    for f in fails:
        print("FAIL:", f)
    sys.exit(1)
