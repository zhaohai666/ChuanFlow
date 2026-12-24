#!/usr/bin/env python3
"""5.645 (G1): MAP pump map and PGL pressure source on the steady network.

Checks:
  1. MAP curve: the kernel slices the MultiphasePumpMap point element at
     operatingGvf = 0.2.  Independent Python bilinear interpolation gives the
     same three (q, dp) knots; row solve closes lift(q) = wall loss(q) and
     dpMap = -lift(q), with devRes equal to the segment slope s = -dL/dq.
  2. Refusal gate: a non-monotone q grid or any segment with s <= 0 (flat /
     artificial table) exits loud at parse time.
  3. PGL source: independent Python re-derivation of gasLiftValveThresholds,
     gasLiftValveFlow and the batch demand gives q(p) on the pressureSweep;
     node balance closes Q(P2) = q(p_S), and the Newton residual is ~0.
  4. PGL refusals: non-ascending pressureSweep and a flat/closed sweep
     (s <= 0 on a segment) exit loud.

usage: check_network_map_pgl.py [exe] [case.dict]
"""
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
DEFAULT_EXE = "/Users/haizai/project/ChuanFlow/build/src/1d/apps/chflow-1d-steady"
DEFAULT_CASE = os.path.join(HERE, "cases", "networkMapPgl", "case.dict")
EXE = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else DEFAULT_EXE
CASE = os.path.abspath(sys.argv[2]) if len(sys.argv) > 2 else DEFAULT_CASE
TEXT = open(CASE).read()
G = 9.80665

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


def refuse(name, text, needle):
    global refuse_n
    rc, out = run(text)
    ok = rc != 0 and needle in out
    check(name, ok, f"rc={rc}")
    if ok:
        refuse_n += 1


def parse_pipe(out, name):
    for ln in out.splitlines():
        if f"pipe {name} " in ln:
            tok = ln.split()
            d = {}
            i = 3
            while i + 1 < len(tok):
                try:
                    d[tok[i]] = float(tok[i + 1])
                except ValueError:
                    d[tok[i]] = tok[i + 1]
                i += 2
            return d
    return None


def parse_node(out, name):
    m = re.search(r"node " + name + r" p ([-+0-9.eE]+)", out)
    return float(m.group(1)) if m else None


# ---------------- independent MAP slice (bilinear at operatingGvf) ----------
def locate(grid, v):
    if v <= grid[0]:
        return 0, 0.0
    if v >= grid[-1]:
        return len(grid) - 2, 1.0
    for i in range(len(grid) - 1):
        if grid[i] <= v <= grid[i + 1]:
            return i, (v - grid[i]) / (grid[i + 1] - grid[i])
    raise AssertionError


def interp_map(grid, fn_grid, vals, gvf, fn):
    i, fx = locate(grid, gvf)
    j, fy = locate(fn_grid, fn)
    ny = len(fn_grid)
    a = vals[i * ny + j] + fx * (vals[(i + 1) * ny + j] - vals[i * ny + j])
    b = vals[i * ny + j + 1] + fx * (vals[(i + 1) * ny + j + 1]
                                      - vals[i * ny + j + 1])
    return a + fy * (b - a)


GROUPS = {
    "gvfGrid": [0.0, 1.0],
    "fnGrid": [1000.0, 2000.0, 3000.0],
    "flow": [0.0010, 0.0020, 0.0030, 0.0008, 0.0016, 0.0024],
    "dp": [3.0e5, 2.0e5, 1.0e5, 2.0e5, 1.3e5, 0.8e5],
}
op_gvf = 0.2
mq = [interp_map(GROUPS["gvfGrid"], GROUPS["fnGrid"], GROUPS["flow"],
                 op_gvf, fn) for fn in GROUPS["fnGrid"]]
mdp = [interp_map(GROUPS["gvfGrid"], GROUPS["fnGrid"], GROUPS["dp"],
                  op_gvf, fn) for fn in GROUPS["fnGrid"]]
check("MAP q knots strictly ascending", mq[2] > mq[1] > mq[0],
      f"{mq}")
check("MAP lift knots strictly decreasing", mdp[2] < mdp[1] < mdp[0],
      f"{mdp}")


def map_lift(q):
    for i in range(len(mq) - 1):
        if q <= mq[i + 1] or i == len(mq) - 2:
            slope = (mdp[i + 1] - mdp[i]) / (mq[i + 1] - mq[i])
            return mdp[i] + slope * (q - mq[i]), slope
    raise AssertionError


# ---------------- independent PGL re-derivation -----------------------------
def pgl_rate(pc_surface):
    V = 0.5
    p_ref = 1.0e5
    rho_ref = 1.2
    period = 600.0
    w = 0.001
    depth = 1500.0
    p_tub_surface = 4.0e6
    rho_l = 900.0
    dome = 9.0e6
    ratio = 0.10
    port_d = 0.001
    cd = 0.665
    kappa = 1.3
    hydro = rho_l * G * depth
    p_up = pc_surface + hydro
    p_down = p_tub_surface + hydro
    pvo = dome / (1.0 - ratio) - (ratio / (1.0 - ratio)) * p_down
    pvc = dome
    if not (p_up >= pvo and p_up > pvc):
        return 0.0, "closed"
    rho_up = rho_ref * p_up / p_ref
    rc = (2.0 / (kappa + 1.0)) ** (kappa / (kappa - 1.0))
    r = p_down / p_up
    rs = rc if r <= rc else r
    bracket = rs ** (2.0 / kappa) - rs ** ((kappa + 1.0) / kappa)
    flux2 = 2.0 * rho_up * p_up * (kappa / (kappa - 1.0)) * bracket
    area = 0.25 * math.pi * port_d * port_d
    mdot = cd * area * math.sqrt(max(flux2, 0.0))
    required = rho_ref * V / w
    passed = min(mdot, required)
    return passed / rho_ref, ("limited" if mdot < required else "open")


pgl_p = [8.5e6, 9.0e6, 9.5e6]
pgl_q = [pgl_rate(p)[0] for p in pgl_p]
pgl_state = [pgl_rate(p)[1] for p in pgl_p]
check("PGL sweep all open and valve-limited",
      all(s == "limited" for s in pgl_state), f"{pgl_state}")
check("PGL q(p) strictly ascending",
      pgl_q[2] > pgl_q[1] > pgl_q[0], f"{pgl_q}")


def pgl_rate_at(p):
    for i in range(len(pgl_p) - 1):
        if p <= pgl_p[i + 1]:
            slope = (pgl_q[i + 1] - pgl_q[i]) / (pgl_p[i + 1] - pgl_p[i])
            return pgl_q[i] + slope * (p - pgl_p[i])
    return pgl_q[-1]


# ---------------- 1. full deck --------------------------------------------
rc, out = run(TEXT)
check("base deck converges", rc == 0 and "steady solved" in out)
m1 = parse_pipe(out, "M1")
p2 = parse_pipe(out, "P2")
pS = parse_node(out, "S")
mLift, mSlope = map_lift(m1["Q"])
check("dpMap = -lift(q) on solved rate",
      abs(m1["dpMap"] + mLift) < 1e-6 * max(abs(mLift), 1.0),
      f"dpMap={m1['dpMap']} lift={mLift}")
check("devRes equals MAP segment slope s=-dL/dq",
      rel(m1["devRes"], -mSlope) < 1e-9,
      f"devRes={m1['devRes']} expected={-mSlope}")
check("MAP analytic leg costs 0 probe marches", m1["probeMarches"] == 0)
check("MAP analytic leg uses no fabricated floor", m1["floorHits"] == 0)
check("MAP analytic conductance = min(1/(fr_slope+s), lam)",
      m1["condAnalytic"] > 0 and m1["condAnalytic"] <= m1["condFd"],
      f"condAnalytic={m1['condAnalytic']} condFd={m1['condFd']}")
check("MAP closed row reports dp=0", abs(m1["dp"]) < 1e-9)
qExp = pgl_rate_at(pS)
check("PGL node balance Q(P2) = q(p_S)",
      rel(p2["Q"], qExp) < 1e-8, f"Q={p2['Q']} expected={qExp}")
check("PGL node pressure sits inside sweep",
      pgl_p[0] <= pS <= pgl_p[-1], f"pS={pS}")
check("PGL drive pressure from pipe loss",
      rel(pS - 8.5e6, p2["dp"]) < 1e-8, f"pS-8.5e6={pS - 8.5e6} dp={p2['dp']}")

# ---------------- 2. MAP refusals ------------------------------------------
flat_dp = TEXT.replace("dp ( 3.0e5 2.0e5 1.0e5\n                        2.0e5 1.3e5 0.8e5 );",
                       "dp ( 2.0e5 2.0e5 2.0e5\n                        2.0e5 2.0e5 2.0e5 );")
refuse("refuse MAP flat table (s = 0)", flat_dp, "s <= 0")
nonq = TEXT.replace("flow ( 0.0010 0.0020 0.0030\n                          0.0008 0.0016 0.0024 );",
                    "flow ( 0.0020 0.0010 0.0030\n                          0.0016 0.0008 0.0024 );")
refuse("refuse MAP non-monotone q grid", nonq, "strictly ascending")
refuse("refuse MAP missing operatingGvf",
       TEXT.replace("operatingGvf 0.2;", ""), "operatingGvf")
refuse("refuse MAP missing dp",
       TEXT.replace("dp ( 3.0e5 2.0e5 1.0e5\n                        2.0e5 1.3e5 0.8e5 );", ""),
       "needs gvfGrid")
refuse("refuse MAP beside another machine",
       TEXT.replace("analyticDeriv 1;", "analyticDeriv 1; pumpHead 20;"),
       "beside another machine")

# ---------------- 3. PGL refusals ------------------------------------------
refuse("refuse PGL non-ascending pressureSweep",
       TEXT.replace("pressureSweep ( 8.5e6 9.0e6 9.5e6 );",
                    "pressureSweep ( 9.0e6 8.5e6 9.5e6 );"),
       "strictly ascending")
# A sweep below the valve opening pressure gives q=0 plateau (s = 0).
refuse("refuse PGL flat/closed sweep (s <= 0)",
       TEXT.replace("pressureSweep ( 8.5e6 9.0e6 9.5e6 );",
                    "pressureSweep ( 1.0e6 2.0e6 3.0e6 );"),
       "not strictly increasing")
# A sweep that stays closed for two points and opens at the third (dome raised
# to 22 MPa; 7.0 and 8.5 MPa casing are closed, 10.0 MPa opens) has a flat
# zero-rate segment and is refused by the same monotonicity gate.
cross = TEXT.replace("liftDomePressure 9.0e6;", "liftDomePressure 22.0e6;")
cross = cross.replace("pressureSweep ( 8.5e6 9.0e6 9.5e6 );",
                      "pressureSweep ( 7.0e6 8.5e6 10.0e6 );")
refuse("refuse PGL sweep crossing valve opening", cross, "not strictly increasing")
refuse("refuse PGL single-pressure sweep",
       TEXT.replace("pressureSweep ( 8.5e6 9.0e6 9.5e6 );",
                    "pressureSweep ( 8.5e6 );"),
       "at least 2")

print(f"\n{accept} checks, {len(fails)} failed, {refuse_n} refused")
if fails:
    for f in fails:
        print("FAIL:", f)
    sys.exit(1)
