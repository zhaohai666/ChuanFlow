#!/usr/bin/env python3
"""5.538 (LOOPDYN): general-loop fully-distributed transient solver
(chflow-1d-transient).

usage: check_transient_loop_dyn.py <solver> <case.dict>

A top-level `loopDyn { bulkModulus <Pa>; [sections <n>;] }` block turns the
case's nodes{} / pipes{} graph into a fully-distributed 1D transient network:
every pipe is split into N sections (per-pipe `sections` / `bulkModulus`
override the block defaults), N+1 face flows Q_k and N cell pressures p_j:

  face k momentum (l = dx between cells, dx/2 on the two boundary faces):
    rho l/A (Q_k - Q_k^-)/dt = pUp - pDown - rho g dz l/L - fr(l, Q_k)
  cell j continuity (C = A dx / K_pipe):
    C (p_j - p_j^-)/dt = Q_j - Q_{j+1}
  free node i continuity (C_i = V_i / B_i):
    C_i (p_i - p_i^-)/dt = sum_in Q_N - sum_out Q_0

with the same Churchill wall law as the lumped row priced on each control
volume's own length. The app prints 17-digit `loopNode` / `loopPipe` rows; the
checker replays every discrete row from the printed values and the declared
grid, verifies the initial state from the case text, and runs arms:
  * the declared mesh (a loop B->C via P2 and B->D->C plus the C->A ring),
  * sections 1 everywhere (lumped-cell discretisation must change the answer),
  * the per-pipe keys removed (loopDyn default sections and bulkModulus),
  * a completely closed loop (no fixed-pressure node: global storage invariant),
  * the undeclared twin (loopDyn and its pipe keys removed: old lumped march,
    no loopDyn/loopNode/loopPipe rows),
  * every loud refusal.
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

DT = 0.01
END_T = 0.5
RHO = 850.0
MU = 0.02
G = 9.80665
DEFAULT_SECTIONS = 3
DEFAULT_BULK = 2.0e8

# The declared grid, mirroring the case text.
NODES = {
    "A": dict(fixed=True, p0=5.0e5),
    "B": dict(fixed=False, p0=3.5e5, vol=0.8, bulk=2.0e8),
    "C": dict(fixed=True, p0=1.2e5),
    "D": dict(fixed=False, p0=2.0e5, vol=0.5, bulk=1.5e8),
}
PIPES = {
    "P1": dict(frm="A", to="B", L=80.0, D=0.10, eps=1.0e-4, elev=4.0,
               N=4, q0=0.020, bulk=2.0e8),
    "P2": dict(frm="B", to="C", L=60.0, D=0.08, eps=1.0e-4, elev=2.0,
               N=3, q0=0.010, bulk=2.0e8),
    "P3": dict(frm="B", to="D", L=100.0, D=0.06, eps=5.0e-5, elev=-3.0,
               N=5, q0=0.006, bulk=2.0e8),
    "P4": dict(frm="D", to="C", L=40.0, D=0.08, eps=1.0e-4, elev=1.0,
               N=DEFAULT_SECTIONS, q0=0.004, bulk=2.0e8),
    "P5": dict(frm="C", to="A", L=70.0, D=0.09, eps=1.0e-4, elev=-2.0,
               N=3, q0=-0.005, bulk=DEFAULT_BULK),
}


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
                cur = {"t": float(tok[1]), "nodes": {}, "pipes": {}}
                frames.append(cur)
            except ValueError:
                pass
        elif cur is None:
            continue
        elif tok[0] == "loopNode" and len(tok) == 4 and tok[2] == "p":
            cur["nodes"][tok[1]] = float(tok[3])
        elif tok[0] == "loopPipe" and len(tok) >= 6 \
                and tok[2] == "sections" and tok[4] == "q":
            try:
                name = tok[1]
                N = int(tok[3])
                if N < 1 or len(tok) != 5 + (N + 1) + 1 + N:
                    continue
                iq = 4
                ip = iq + 1 + (N + 1)
                if tok[ip] != "p":
                    continue
                qs = [float(v) for v in tok[iq + 1:ip]]
                ps = [float(v) for v in tok[ip + 1:]]
                cur["pipes"][name] = {"N": N, "q": qs, "p": ps}
            except ValueError:
                pass
    return frames


def churchill(re, rr):
    re = max(re, 1e-12)
    a1 = (7.0 / re) ** 0.9 + 0.27 * rr
    a = (2.457 * math.log(1.0 / a1)) ** 16
    b = (37530.0 / re) ** 16
    return 8.0 * ((8.0 / re) ** 12 + (a + b) ** (-1.5)) ** (1.0 / 12.0)


def friction_signed(p, l, q):
    """Signed Churchill friction drop over a control volume of length l."""
    if q == 0.0:
        return 0.0
    area = 0.25 * math.pi * p["D"] * p["D"]
    v = q / area
    re = RHO * abs(v) * p["D"] / MU
    f = churchill(re, p["eps"] / p["D"])
    dp = (f * l / p["D"]) * RHO * v * v / 2.0
    return dp if q > 0.0 else -dp


def replay(frames, nodes, pipes, tag, dt=DT, end_t=END_T):
    """Replay every discrete row and the declared initial state."""
    worst = {"time": 0.0, "init_node": 0.0, "init_q": 0.0, "init_p": 0.0,
             "shape": 0.0, "mom": 0.0, "cell": 0.0, "node": 0.0}
    for n, f in enumerate(frames):
        exp_t = min(n * dt, end_t)
        worst["time"] = max(worst["time"], abs(f["t"] - exp_t))
        # every declared node/pipe appears exactly once with the right shape
        if set(f["nodes"]) != set(nodes) or set(f["pipes"]) != set(pipes):
            worst["shape"] = 1.0
            continue
        for pname, p in pipes.items():
            if f["pipes"][pname]["N"] != p["N"] \
                    or len(f["pipes"][pname]["q"]) != p["N"] + 1 \
                    or len(f["pipes"][pname]["p"]) != p["N"]:
                worst["shape"] = 1.0
        if n == 0:
            for name, nd in nodes.items():
                worst["init_node"] = max(
                    worst["init_node"],
                    abs(f["nodes"][name] - nd["p0"]) / max(1.0, abs(nd["p0"])))
            for pname, p in pipes.items():
                m = f["pipes"][pname]
                for q in m["q"]:
                    worst["init_q"] = max(worst["init_q"],
                                          abs(q - p["q0"]))
                pa = nodes[p["frm"]]["p0"]
                pb = nodes[p["to"]]["p0"]
                for j, pc in enumerate(m["p"]):
                    want = pa + (j + 0.5) / p["N"] * (pb - pa)
                    worst["init_p"] = max(worst["init_p"],
                                          abs(pc - want))
            continue
        prev = frames[n - 1]
        # face momentum rows
        for pname, p in pipes.items():
            m = f["pipes"][pname]
            mp = prev["pipes"][pname]
            N = p["N"]
            area = 0.25 * math.pi * p["D"] * p["D"]
            dx = p["L"] / N
            for k in range(N + 1):
                l = 0.5 * dx if k in (0, N) else dx
                inertia = RHO * l / area
                q = m["q"][k]
                qp = mp["q"][k]
                if k == 0:
                    p_up, p_dn = f["nodes"][p["frm"]], m["p"][0]
                elif k == N:
                    p_up, p_dn = m["p"][N - 1], f["nodes"][p["to"]]
                else:
                    p_up, p_dn = m["p"][k - 1], m["p"][k]
                grav = RHO * G * p["elev"] * (l / p["L"])
                fr = friction_signed(p, l, q)
                res = inertia * (q - qp) / dt - (p_up - p_dn) + grav + fr
                scale = abs(inertia * (q - qp) / dt) \
                    + abs(p_up - p_dn) + abs(grav) + abs(fr) + 1.0
                worst["mom"] = max(worst["mom"], abs(res) / scale)
            # cell continuity rows
            C = area * dx / p["bulk"]
            for j in range(N):
                res = C * (m["p"][j] - mp["p"][j]) / dt \
                    - (m["q"][j] - m["q"][j + 1])
                scale = abs(C * (m["p"][j] - mp["p"][j]) / dt) \
                    + abs(m["q"][j]) + abs(m["q"][j + 1]) + 1.0
                worst["cell"] = max(worst["cell"], abs(res) / scale)
        # free node continuity rows
        for name, nd in nodes.items():
            if nd["fixed"]:
                continue
            stor = nd["vol"] / nd["bulk"] \
                * (f["nodes"][name] - prev["nodes"][name]) / dt
            netin = 0.0
            for pname, p in pipes.items():
                if p["to"] == name:
                    netin += f["pipes"][pname]["q"][p["N"]]
                if p["frm"] == name:
                    netin -= f["pipes"][pname]["q"][0]
            res = stor - netin
            scale = abs(stor) + abs(netin) + 1.0
            worst["node"] = max(worst["node"], abs(res) / scale)
    return worst


def check_case(out, nodes, pipes, tag, dt=DT, end_t=END_T):
    frames = parse(out)
    nsteps = int(round(end_t / dt))
    ok(f"{tag}: {len(frames)} frames",
       len(frames) == nsteps + 1, f"{len(frames)} vs {nsteps + 1}")
    if len(frames) != nsteps + 1:
        return frames, None
    worst = replay(frames, nodes, pipes, tag, dt, end_t)
    ok(f"{tag}: frame clock is n*dt", worst["time"] < 1e-9,
       f"max {worst['time']:.3e} s")
    ok(f"{tag}: node/pipe row shapes match the declared grid",
       worst["shape"] == 0.0, f"worst {worst['shape']}")
    ok(f"{tag}: t=0 node pressures are the declared ones",
       worst["init_node"] < 1e-12, f"max rel {worst['init_node']:.3e}")
    ok(f"{tag}: t=0 face flows are initialFlow",
       worst["init_q"] < 1e-15, f"max {worst['init_q']:.3e}")
    ok(f"{tag}: t=0 cell pressures interpolate the end nodes",
       worst["init_p"] < 1e-6, f"max {worst['init_p']:.3e} Pa")
    ok(f"{tag}: face momentum rows replay",
       worst["mom"] < 1e-8, f"max rel {worst['mom']:.3e}")
    ok(f"{tag}: cell continuity rows replay",
       worst["cell"] < 1e-8, f"max rel {worst['cell']:.3e}")
    ok(f"{tag}: free-node continuity rows replay",
       worst["node"] < 1e-8, f"max rel {worst['node']:.3e}")
    return frames, worst


def find_block(text, keyword):
    m = re.search(r"(?m)^" + re.escape(keyword) + r"\s*\{", text)
    if not m:
        raise SystemExit(f"find_block: no {keyword}")
    i = text.index("{", m.start())
    depth = 0
    j = i
    while j < len(text):
        if text[j] == "{":
            depth += 1
        elif text[j] == "}":
            depth -= 1
            if depth == 0:
                return m.start(), j + 1
        j += 1
    raise SystemExit(f"find_block: unbalanced {keyword}")


def edit_block(text, keyword, fn):
    s, e = find_block(text, keyword)
    return text[:s] + fn(text[s:e]) + text[e:]


def drop_block(text, keyword):
    s, e = find_block(text, keyword)
    return text[:s] + text[e:]


def append_block(text, block):
    m = re.search(r"(?m)^time\s*\{", text)
    if not m:
        raise SystemExit("append_block: no time block")
    return text[:m.start()] + block + "\n\n" + text[m.start():]


# =========================== main declared case ============================
rc, out = run_text(BASE)
ok("declared case ran", rc == 0, f"rc={rc}")
frames, worst = check_case(out, NODES, PIPES, "main")
end = frames[-1]
ok("main: loop splits into the two B -> C paths (P2 and P3 positive)",
   end["pipes"]["P2"]["q"][0] > 0.005
   and end["pipes"]["P3"]["q"][0] > 0.003,
   f"P2 {end['pipes']['P2']['q'][0]:.5g} P3 "
   f"{end['pipes']['P3']['q'][0]:.5g}")
ok("main: the C -> A ring pipe carries reverse flow (Q < 0)",
   end["pipes"]["P5"]["q"][0] < 0.0
   and all(f["pipes"]["P5"]["q"][0] < 0.0 for f in frames),
   f"Q_P5 {end['pipes']['P5']['q'][0]:.6g}")
ok("main: the larger-bore B -> C path P2 beats the small-bore B -> D -> C "
   "path P3 at the split",
   end["pipes"]["P2"]["q"][0] > end["pipes"]["P3"]["q"][0])
ok("main: free junctions settle inside the anchor pressures",
   1.2e5 < end["nodes"]["B"] < 5.0e5
   and 1.2e5 < end["nodes"]["D"] < 5.0e5,
   f"B {end['nodes']['B']:.6g} D {end['nodes']['D']:.6g}")
# Distributed witness: cell pressures vary along every pipe, and face flows
# vary along moving pipes (storage inside the pipe).
cell_ranges = {}
for pname in PIPES:
    ps = end["pipes"][pname]["p"]
    cell_ranges[pname] = max(ps) - min(ps)
ok("main: cell pressures vary along every pipe (distributed gradient)",
   all(v > 1e3 for v in cell_ranges.values()),
   "min range %.4g Pa" % min(cell_ranges.values()))
spread = {}
for pname in ["P1", "P2", "P3", "P4"]:
    best = 0.0
    for f in frames[1:]:
        qs = f["pipes"][pname]["q"]
        best = max(best, max(qs) - min(qs))
    spread[pname] = best
ok("main: face flows differ inside a pipe (in-pipe storage transient)",
   all(v > 1e-5 for v in spread.values()),
   "min spread %.3g m3/s" % min(spread.values()))

# =========================== sections = 1 arm =============================
s1 = re.sub(r"sections\s+\d+\s*;", "sections 1;", BASE)
ok("sections=1 variant built", s1 != BASE)
rc, out = run_text(s1)
ok("sections=1 arm ran", rc == 0, f"rc={rc}")
pipes1 = {k: dict(v, N=1) for k, v in PIPES.items()}
frames1, _ = check_case(out, NODES, pipes1, "sections1")
ok("sections=1 arm: each pipe is one cell with two faces",
   all(f["pipes"][k]["N"] == 1 for f in frames1 for k in PIPES))
ok("sections=1 arm changes the transient (distributed != lumped-cell)",
   abs(frames1[-1]["nodes"]["B"] - end["nodes"]["B"]) > 1e3,
   f"B {frames1[-1]['nodes']['B']:.6g} vs {end['nodes']['B']:.6g}")

# =========================== defaults arm =================================
def strip_pipe_keys(block):
    block = re.sub(r"\s*sections\s+\d+\s*;", "", block)
    block = re.sub(r"\s*bulkModulus\s+[-+0-9.eE]+\s*;", "", block)
    return block


defs = edit_block(BASE, "pipes", strip_pipe_keys)
ok("defaults variant built", defs != BASE)
rc, out = run_text(defs)
ok("defaults arm ran", rc == 0, f"rc={rc}")
pipes_d = {k: dict(v, N=DEFAULT_SECTIONS, bulk=DEFAULT_BULK)
           for k, v in PIPES.items()}
frames_d, _ = check_case(out, NODES, pipes_d, "defaults")
ok("defaults arm: every pipe inherits loopDyn sections and bulkModulus",
   all(f["pipes"][k]["N"] == DEFAULT_SECTIONS
       for f in frames_d for k in PIPES))

# =========================== closed loop arm ==============================
closed = BASE.replace(
    "    A { fixedPressure 5.0e5; }",
    "    A { volume 0.6; bulkModulus 2.0e8; pressure 5.0e5; }")
closed = closed.replace(
    "    C { fixedPressure 1.2e5; }",
    "    C { volume 0.7; bulkModulus 2.0e8; pressure 1.2e5; }")
closed = closed.replace("    endTime 0.5;", "    endTime 2.0;")
ok("closed-loop variant built", closed != BASE)
rc, out = run_text(closed)
ok("closed-loop arm ran (no fixed-pressure datum)", rc == 0, f"rc={rc}")
nodes_c = dict(NODES)
nodes_c["A"] = dict(fixed=False, p0=5.0e5, vol=0.6, bulk=2.0e8)
nodes_c["C"] = dict(fixed=False, p0=1.2e5, vol=0.7, bulk=2.0e8)
frames_c, _ = check_case(out, nodes_c, PIPES, "closed", end_t=2.0)
# global storage invariant: sum over free nodes + all cells of C (p - p0) = 0
inv_worst = 0.0
cap_tot = 0.0
for name, nd in nodes_c.items():
    cap_tot += nd["vol"] / nd["bulk"]
for pname, p in PIPES.items():
    area = 0.25 * math.pi * p["D"] * p["D"]
    cap_tot += p["N"] * area * (p["L"] / p["N"]) / p["bulk"]
inv_scale = cap_tot * (5.0e5 - 1.2e5)
for f in frames_c:
    tot = 0.0
    for name, nd in nodes_c.items():
        tot += nd["vol"] / nd["bulk"] * (f["nodes"][name] - nd["p0"])
    for pname, p in PIPES.items():
        m = f["pipes"][pname]
        area = 0.25 * math.pi * p["D"] * p["D"]
        C = area * (p["L"] / p["N"]) / p["bulk"]
        for j, pc in enumerate(m["p"]):
            pa = nodes_c[p["frm"]]["p0"]
            pb = nodes_c[p["to"]]["p0"]
            p0j = pa + (j + 0.5) / p["N"] * (pb - pa)
            tot += C * (pc - p0j)
    inv_worst = max(inv_worst, abs(tot))
ok("closed loop: global compressible storage is conserved every frame",
   inv_worst < 1e-8 * inv_scale,
   f"max |sum C dp| {inv_worst:.3e} vs scale {inv_scale:.3e}")
spread0 = 5.0e5 - 1.2e5
nd_last = [frames_c[-1]["nodes"][k] for k in nodes_c]
ok("closed loop: pressure differences relax without any fixed anchor",
   max(nd_last) - min(nd_last) < spread0
   and max(nd_last) - min(nd_last) > 1e4,
   f"spread {max(nd_last) - min(nd_last):.6g} < {spread0:.6g}")

# =========================== undeclared twin ==============================
twin = drop_block(BASE, "loopDyn")
twin = edit_block(twin, "pipes", strip_pipe_keys)
# The old lumped march bounds a node's tracked liquid volume by its volume,
# so the twin gives B and D liquid headroom (liquidFraction 0.5); the
# distributed solver needs no such key.
twin = twin.replace(
    "B { volume 0.8; bulkModulus 2.0e8; pressure 3.5e5; }",
    "B { volume 0.8; bulkModulus 2.0e8; pressure 3.5e5;"
    " liquidFraction 0.5; }")
twin = twin.replace(
    "D { volume 0.5; bulkModulus 1.5e8; pressure 2.0e5; }",
    "D { volume 0.5; bulkModulus 1.5e8; pressure 2.0e5;"
    " liquidFraction 0.5; }")
ok("twin variant built",
   twin != BASE and not re.search(r"(?m)^loopDyn\s*\{", twin))
rc, out_t = run_text(twin)
ok("undeclared twin ran on the lumped march", rc == 0, f"rc={rc}")
ok("undeclared twin prints no loopDyn/loopNode/loopPipe rows",
   "loopDyn" not in out_t and "loopNode" not in out_t
   and "loopPipe" not in out_t)
ok("undeclared twin keeps the old transient march format",
   "transient solved: steps=50" in out_t and "transient: 4 nodes, 5 pipes"
   in out_t and " node A p " in out_t and " pipe P1 Q " in out_t)
ft = parse(out_t)
ok("undeclared twin emits only old t/node/pipe frames",
   len(ft) == len(frames)
   and all(len(f["pipes"]) == 0 for f in ft))

# =========================== loud refusals ================================
def refuse(name, text, needle):
    rc, out = run_text(text)
    ok(f"refuses {name}", rc != 0 and needle in out,
       f"rc={rc} needle={'hit' if needle in out else 'miss'}")


def in_loop(body):
    return edit_block(BASE, "loopDyn", lambda b: body)


def replace_once(text, old, new):
    if old not in text:
        raise SystemExit(f"replace_once: missing {old[:60]!r}")
    return text.replace(old, new, 1)


refuse("an unknown loopDyn key",
       replace_once(BASE, "    sections 3;\n}\n\ntime",
                    "    sections 3;\n    bogus 1;\n}\n\ntime"),
       "loopDyn declares unknown key 'bogus'")
refuse("loopDyn without bulkModulus",
       edit_block(BASE, "loopDyn",
                  lambda b: "loopDyn\n{\n    sections 3;\n}"),
       "loopDyn needs bulkModulus")
refuse("loopDyn bulkModulus zero",
       edit_block(BASE, "loopDyn",
                  lambda b: b.replace("bulkModulus 2.0e8;",
                                      "bulkModulus 0;")),
       "loopDyn bulkModulus must be positive")
refuse("loopDyn bulkModulus negative",
       edit_block(BASE, "loopDyn",
                  lambda b: b.replace("bulkModulus 2.0e8;",
                                      "bulkModulus -2.0e8;")),
       "loopDyn bulkModulus must be positive")
refuse("loopDyn sections zero",
       replace_once(BASE, "    sections 3;\n}\n\ntime",
                    "    sections 0;\n}\n\ntime"),
       "loopDyn sections must be a positive integer")
refuse("loopDyn sections fractional",
       replace_once(BASE, "    sections 3;\n}\n\ntime",
                    "    sections 2.5;\n}\n\ntime"),
       "loopDyn sections must be a positive integer")
refuse("an empty loopDyn block",
       edit_block(BASE, "loopDyn", lambda b: "loopDyn {}"),
       "loopDyn needs bulkModulus")
refuse("pipe sections zero",
       replace_once(BASE, "sections 4;", "sections 0;"),
       "pipe 'P1' sections must be a positive integer")
refuse("pipe sections fractional",
       replace_once(BASE, "sections 4;", "sections 2.5;"),
       "pipe 'P1' sections must be a positive integer")
refuse("pipe bulkModulus zero",
       replace_once(BASE, "bulkModulus 2.0e8; }", "bulkModulus 0; }"),
       "pipe 'P2' bulkModulus must be positive")
refuse("pipe sections without loopDyn",
       drop_block(BASE, "loopDyn"),
       "declares sections without a top-level loopDyn")
no_loop = drop_block(BASE, "loopDyn")
only_bulk = edit_block(no_loop, "pipes",
                       lambda b: re.sub(r"\s*sections\s+\d+\s*;", "", b))
refuse("pipe bulkModulus without loopDyn",
       only_bulk,
       "declares bulkModulus without a top-level loopDyn")
refuse("a valve on a loop pipe",
       replace_once(BASE, "initialFlow 0.020; }",
                    "initialFlow 0.020; valve 5; }"),
       "loopDyn: pipe 'P1' declares")
refuse("a pipe controller under loopDyn",
       replace_once(BASE, "initialFlow 0.020; }",
                    "initialFlow 0.020; controllers { type pid; kp 1; } }"),
       "loopDyn: pipe 'P1' declares")
refuse("a coupled resistance under loopDyn",
       replace_once(BASE, "initialFlow 0.020; }",
                    "initialFlow 0.020; coupledResistance 1e4; }"),
       "loopDyn: pipe 'P1' declares")
refuse("a yield stress under loopDyn",
       replace_once(BASE, "initialFlow 0.010;\n         bulkModulus 2.0e8; }",
                    "initialFlow 0.010; yieldStress 5;\n"
                    "         bulkModulus 2.0e8; }"),
       "loopDyn: pipe 'P2' declares")
refuse("hydrateRate on a loop node",
       replace_once(BASE, "B { volume 0.8; bulkModulus 2.0e8;",
                    "B { volume 0.8; bulkModulus 2.0e8; hydrateRate 0.01;"),
       "loopDyn: node 'B' declares")
refuse("liquidFraction on a loop node",
       replace_once(BASE, "B { volume 0.8; bulkModulus 2.0e8;",
                    "B { volume 0.8; bulkModulus 2.0e8; liquidFraction 0.5;"),
       "loopDyn: node 'B' declares")
refuse("energy{} with loopDyn",
       append_block(BASE,
                    "energy { heatCapacity 1000; ambientTemperature 300; }"),
       "loopDyn cannot be combined")
refuse("sources{} with loopDyn",
       append_block(BASE, "sources { S1 { node B; rate 0.001; } }"),
       "loopDyn cannot be combined")
refuse("tracers{} with loopDyn",
       append_block(BASE, "tracers { count 1; names (T1); }"),
       "loopDyn cannot be combined")
refuse("station{} with loopDyn",
       append_block(BASE, "station { V1 { node B; area 1.0; } }"),
       "loopDyn cannot be combined")
refuse("options steadyState ON with loopDyn",
       append_block(BASE, "options { steadyState ON; }"),
       "loopDyn cannot be combined")
refuse("a free node without a volume",
       replace_once(BASE, "B { volume 0.8; bulkModulus 2.0e8; pressure 3.5e5; }",
                    "B { bulkModulus 2.0e8; pressure 3.5e5; }"),
       "loopDyn: free node 'B' needs a positive volume")
refuse("a free node without a bulkModulus",
       replace_once(BASE, "B { volume 0.8; bulkModulus 2.0e8; pressure 3.5e5; }",
                    "B { volume 0.8; pressure 3.5e5; }"),
       "loopDyn: free node 'B' needs a positive bulkModulus")
refuse("a pipe naming an unknown from node",
       replace_once(BASE, "P1 { from A; to B;", "P1 { from Z; to B;"),
       "loopDyn: pipe 'P1' from unknown node 'Z'")
refuse("a pipe naming an unknown to node",
       replace_once(BASE, "P1 { from A; to B;", "P1 { from A; to Z;"),
       "loopDyn: pipe 'P1' to unknown node 'Z'")
refuse("a zero-length pipe",
       replace_once(BASE, "P1 { from A; to B; length 80;",
                    "P1 { from A; to B; length 0;"),
       "loopDyn: pipe 'P1' length must be positive")
refuse("a zero-diameter pipe",
       replace_once(BASE, "P1 { from A; to B; length 80; diameter 0.10;",
                    "P1 { from A; to B; length 80; diameter 0;"),
       "loopDyn: pipe 'P1' diameter must be positive")
refuse("adaptive cfl with loopDyn",
       replace_once(BASE, "    dt 0.01;\n", "    dt 0.01;\n    cfl 0.5;\n"),
       "adaptive time controls")
refuse("endController with loopDyn",
       replace_once(BASE, "    reportEvery 1;\n",
                    "    reportEvery 1;\n    endController P1;\n"),
       "endController is not supported")
refuse("checkpoint with loopDyn",
       append_block(BASE, 'checkpoint { prefix "cp"; every 5; }'),
       "checkpoint/restart is not supported")

print()
if FAILS:
    print(f"FAILED ({len(FAILS)}): " + ", ".join(FAILS))
    sys.exit(1)
print("all loopDyn checks passed")
