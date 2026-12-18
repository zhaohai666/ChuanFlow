#!/usr/bin/env python3
"""5.539 (LOOPDRV): distributed loop steady pre-heat and scheduled boundary
pressure / node injection (chflow-1d-transient).

usage: check_transient_loop_drive.py <solver> <case.dict>

On top of 5.538's general-loop fully-distributed march, a `loopDyn{}` block
may now declare:

  steadyInit true;                steady hydraulic pre-heat on the same grid
  pressureSchedule { <node> { events { eN { t ...; p ...; } } } }
  injectionSchedule { <node> { events { eN { t ...; rate ...; } } } }

Fixed-pressure nodes with a pressureSchedule take the table value at the
implicit new time; free nodes with an injectionSchedule add the signed
volumetric rate (m3/s) to their continuity balance. steadyInit solves

  faces:  -(pUp - pDown) + grav + fr(l, Q_k) = 0
  cells:  -(Q_j - Q_{j+1}) = 0
  free:   -netIn - inj = 0

and uses the result as the t = 0 state. All keys are opt-in: without them the
5.538 default march is unchanged.

The checker is pure stdlib and only reads the printed 17-digit rows plus the
case text: it replays every discrete row with the event tables, checks the
boundary pressure at every frame, verifies the steady state both by residual
and against an independent reduced steady solver (node balances + one
momentum row per pipe, finite-difference Newton), and runs arms:
  * the declared case (steadyInit + pressure ramp + signed injection table),
  * steadyInit alone (the transient must sit exactly on its steady fixed point),
  * the plain keys-removed case and the explicit `steadyInit false` twin
    (byte-identical output, 5.538 linear initial state),
  * pressureSchedule alone from the linear initial state,
  * injectionSchedule alone from steady (pressure rises under injection),
  * a duplicate-time step table (after-value rule at the jump instant),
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

PRESS_A = ([0.0, 0.2, 0.5], [5.0e5, 4.4e5, 4.4e5])
INJ_B = ([0.0, 0.1, 0.2, 0.3, 0.5],
         [0.0, 1.0e-3, 1.0e-3, -5.0e-4, -5.0e-4])
STEP_B = ([0.0, 0.05, 0.05, 0.5], [0.0, 0.0, 2.0e-3, 2.0e-3])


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


def table_at(tbl, t):
    """Mirror of eventTableAt: hold outside, linear inside, after-value at
    a step instant (upper bound of t)."""
    ts, vs = tbl
    if t < ts[0]:
        return vs[0]
    if t >= ts[-1]:
        return vs[-1]
    lo, hi = 0, len(ts)
    while lo < hi:
        mid = (lo + hi) // 2
        if ts[mid] <= t:
            lo = mid + 1
        else:
            hi = mid
    i = lo
    span = ts[i] - ts[i - 1]
    if not (span > 0):
        return vs[i]
    return vs[i - 1] + (t - ts[i - 1]) / span * (vs[i] - vs[i - 1])


def churchill(re, rr):
    re = max(re, 1e-12)
    a1 = (7.0 / re) ** 0.9 + 0.27 * rr
    a = (2.457 * math.log(1.0 / a1)) ** 16
    b = (37530.0 / re) ** 16
    return 8.0 * ((8.0 / re) ** 12 + (a + b) ** (-1.5)) ** (1.0 / 12.0)


def friction_signed(p, l, q):
    if q == 0.0:
        return 0.0
    area = 0.25 * math.pi * p["D"] * p["D"]
    v = q / area
    re = RHO * abs(v) * p["D"] / MU
    f = churchill(re, p["eps"] / p["D"])
    dp = (f * l / p["D"]) * RHO * v * v / 2.0
    return dp if q > 0.0 else -dp


def replay(frames, nodes, pipes, tag, dt=DT, end_t=END_T, steady=False,
           press_sched=None, inj_sched=None):
    """Replay every discrete row from the printed values, checking the
    boundary pressure schedule at every frame and the injection rate in the
    free-node balance."""
    press_sched = press_sched or {}
    inj_sched = inj_sched or {}
    worst = {"time": 0.0, "init_node": 0.0, "init_q": 0.0, "init_p": 0.0,
             "shape": 0.0, "mom": 0.0, "cell": 0.0, "node": 0.0,
             "boundary": 0.0}
    for n, f in enumerate(frames):
        exp_t = min(n * dt, end_t)
        worst["time"] = max(worst["time"], abs(f["t"] - exp_t))
        if set(f["nodes"]) != set(nodes) or set(f["pipes"]) != set(pipes):
            worst["shape"] = 1.0
            continue
        for pname, p in pipes.items():
            if f["pipes"][pname]["N"] != p["N"] \
                    or len(f["pipes"][pname]["q"]) != p["N"] + 1 \
                    or len(f["pipes"][pname]["p"]) != p["N"]:
                worst["shape"] = 1.0
        # fixed-pressure boundary at every frame
        for name, nd in nodes.items():
            if not nd["fixed"]:
                continue
            if name in press_sched:
                want = table_at(press_sched[name], f["t"])
            else:
                want = nd["p0"]
            worst["boundary"] = max(
                worst["boundary"],
                abs(f["nodes"][name] - want) / max(1.0, abs(want)))
        if n == 0:
            if not steady:
                for name, nd in nodes.items():
                    worst["init_node"] = max(
                        worst["init_node"],
                        abs(f["nodes"][name] - nd["p0"])
                        / max(1.0, abs(nd["p0"])))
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
        # free node continuity rows (with scheduled injection at frame time)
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
            inj = table_at(inj_sched[name], f["t"]) if name in inj_sched \
                else 0.0
            res = stor - netin - inj
            scale = abs(stor) + abs(netin) + abs(inj) + 1.0
            worst["node"] = max(worst["node"], abs(res) / scale)
    return worst


# ------------- independent reduced steady solver (finite-diff Newton) ------
def solve_dense(A, b):
    n = len(b)
    M = [row[:] + [b[i]] for i, row in enumerate(A)]
    for c in range(n):
        piv = max(range(c, n), key=lambda r: abs(M[r][c]))
        M[c], M[piv] = M[piv], M[c]
        pv = M[c][c]
        for r in range(c + 1, n):
            fac = M[r][c] / pv
            if fac != 0.0:
                for k in range(c, n + 1):
                    M[r][k] -= fac * M[c][k]
    x = [0.0] * n
    for r in range(n - 1, -1, -1):
        s = M[r][n] - sum(M[r][k] * x[k] for k in range(r + 1, n))
        x[r] = s / M[r][r]
    return x


def steady_solve(press_sched, inj_sched):
    """Solve the steady network in reduced form: unknowns pB, pD and the five
    pipe flows; equations are the two free-node balances and one momentum row
    per pipe (p_from - p_to - rho*g*elev - friction(L, Q) = 0)."""
    free_names = [n for n, nd in NODES.items() if not nd["fixed"]]
    fixed_p = {}
    for n, nd in NODES.items():
        if nd["fixed"]:
            fixed_p[n] = (table_at(press_sched[n], 0.0)
                          if n in press_sched else nd["p0"])
    pnames = list(PIPES)
    inj0 = {n: (table_at(inj_sched[n], 0.0) if n in inj_sched else 0.0)
            for n in free_names}

    def unpack(x):
        nd = dict(fixed_p)
        for i, n in enumerate(free_names):
            nd[n] = x[i]
        q = {p: x[len(free_names) + i] for i, p in enumerate(pnames)}
        return nd, q

    def residual(x):
        nd, q = unpack(x)
        F = []
        for n in free_names:
            netin = inj0[n]
            for pn, p in PIPES.items():
                if p["to"] == n:
                    netin += q[pn]
                if p["frm"] == n:
                    netin -= q[pn]
            F.append(netin)
        for pn, p in PIPES.items():
            pf = nd[p["frm"]]
            pt = nd[p["to"]]
            F.append(pf - pt - RHO * G * p["elev"]
                     - friction_signed(p, p["L"], q[pn]))
        return F

    x = [NODES[n]["p0"] for n in free_names] + [PIPES[p]["q0"]
                                                for p in pnames]
    for _ in range(80):
        F = residual(x)
        scale = []
        for i in range(len(x)):
            if i < len(free_names):
                scale.append(abs(x[i]) * 1e-2 + 1.0)
            else:
                # momentum rows: pressure scale
                scale.append(max(abs(PIPES[pnames[i - len(free_names)]]
                                     ["elev"]) * RHO * G, 1e5))
        if max(abs(F[i]) / scale[i] for i in range(len(F))) < 1e-13:
            break
        J = [[0.0] * len(x) for _ in x]
        for j in range(len(x)):
            h = max(1e-7 * abs(x[j]), 1e-8)
            xp = x[:]
            xm = x[:]
            xp[j] += h
            xm[j] -= h
            Fp = residual(xp)
            Fm = residual(xm)
            for i in range(len(x)):
                J[i][j] = (Fp[i] - Fm[i]) / (2.0 * h)
        dx = solve_dense(J, [-v for v in F])
        lam = 1.0
        norm0 = sum((F[i] / scale[i]) ** 2 for i in range(len(F)))
        for _ls in range(30):
            xt = [x[i] + lam * dx[i] for i in range(len(x))]
            Ft = residual(xt)
            normt = sum((Ft[i] / scale[i]) ** 2 for i in range(len(Ft)))
            if normt < norm0 or norm0 < 1e-28:
                x = xt
                break
            lam *= 0.5
        else:
            x = [x[i] + lam * dx[i] for i in range(len(x))]
    nd, q = unpack(x)
    return nd, q


def steady_row_worst(frame, steady=True, press_sched=None, inj_sched=None):
    """Scaled residual of the steady rows evaluated on a printed frame."""
    press_sched = press_sched or {}
    inj_sched = inj_sched or {}
    w_mom = w_cell = w_node = 0.0
    for pname, p in PIPES.items():
        m = frame["pipes"][pname]
        N = p["N"]
        dx = p["L"] / N
        for k in range(N + 1):
            l = 0.5 * dx if k in (0, N) else dx
            q = m["q"][k]
            if k == 0:
                p_up, p_dn = frame["nodes"][p["frm"]], m["p"][0]
            elif k == N:
                p_up, p_dn = m["p"][N - 1], frame["nodes"][p["to"]]
            else:
                p_up, p_dn = m["p"][k - 1], m["p"][k]
            grav = RHO * G * p["elev"] * (l / p["L"])
            fr = friction_signed(p, l, q)
            res = -(p_up - p_dn) + grav + fr
            scale = abs(p_up - p_dn) + abs(grav) + abs(fr) + 1.0
            w_mom = max(w_mom, abs(res) / scale)
        for j in range(N):
            res = m["q"][j] - m["q"][j + 1]
            scale = abs(m["q"][j]) + abs(m["q"][j + 1]) + 1.0
            w_cell = max(w_cell, abs(res) / scale)
    for name, nd in NODES.items():
        if nd["fixed"]:
            continue
        netin = 0.0
        for pname, p in PIPES.items():
            if p["to"] == name:
                netin += frame["pipes"][pname]["q"][p["N"]]
            if p["frm"] == name:
                netin -= frame["pipes"][pname]["q"][0]
        inj = table_at(inj_sched[name], 0.0) if name in inj_sched else 0.0
        res = netin + inj
        scale = abs(netin) + abs(inj) + 1.0
        w_node = max(w_node, abs(res) / scale)
    return w_mom, w_cell, w_node


def check_case(out, nodes, pipes, tag, dt=DT, end_t=END_T, steady=False,
               press_sched=None, inj_sched=None):
    frames = parse(out)
    nsteps = int(round(end_t / dt))
    ok(f"{tag}: {len(frames)} frames",
       len(frames) == nsteps + 1, f"{len(frames)} vs {nsteps + 1}")
    if len(frames) != nsteps + 1:
        return frames, None
    worst = replay(frames, nodes, pipes, tag, dt, end_t, steady,
                   press_sched, inj_sched)
    ok(f"{tag}: frame clock is n*dt", worst["time"] < 1e-9,
       f"max {worst['time']:.3e} s")
    ok(f"{tag}: node/pipe row shapes match the declared grid",
       worst["shape"] == 0.0, f"worst {worst['shape']}")
    if not steady:
        ok(f"{tag}: t=0 node pressures are the declared ones",
           worst["init_node"] < 1e-12, f"max rel {worst['init_node']:.3e}")
        ok(f"{tag}: t=0 face flows are initialFlow",
           worst["init_q"] < 1e-15, f"max {worst['init_q']:.3e}")
        ok(f"{tag}: t=0 cell pressures interpolate the end nodes",
           worst["init_p"] < 1e-6, f"max {worst['init_p']:.3e} Pa")
    ok(f"{tag}: fixed boundary pressures follow the schedule",
       worst["boundary"] < 1e-12, f"max rel {worst['boundary']:.3e}")
    ok(f"{tag}: face momentum rows replay",
       worst["mom"] < 1e-8, f"max rel {worst['mom']:.3e}")
    ok(f"{tag}: cell continuity rows replay",
       worst["cell"] < 1e-8, f"max rel {worst['cell']:.3e}")
    ok(f"{tag}: free-node continuity rows replay (incl. injection)",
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


def loop_with(body):
    """Replace the whole loopDyn block by the base defaults plus `body`."""
    return edit_block(
        BASE, "loopDyn",
        lambda b: "loopDyn\n{\n    bulkModulus 2.0e8;\n    sections 3;\n"
        + body + "\n}")


def replace_once(text, old, new):
    if old not in text:
        raise SystemExit(f"replace_once: missing {old[:60]!r}")
    return text.replace(old, new, 1)


PRESS_BODY = """    pressureSchedule
    {
        A
        {
            events
            {
                e0 { t 0; p 5.0e5; }
                e1 { t 0.2; p 4.4e5; }
                e2 { t 0.5; p 4.4e5; }
            }
        }
    }"""

INJ_BODY = """    injectionSchedule
    {
        B
        {
            events
            {
                e0 { t 0; rate 0; }
                e1 { t 0.1; rate 0.001; }
                e2 { t 0.2; rate 0.001; }
                e3 { t 0.3; rate -0.0005; }
                e4 { t 0.5; rate -0.0005; }
            }
        }
    }"""

INJ_CONST_BODY = """    injectionSchedule
    {
        B
        {
            events
            {
                e0 { t 0; rate 0.001; }
                e1 { t 0.5; rate 0.001; }
            }
        }
    }"""

STEP_BODY = """    injectionSchedule
    {
        B
        {
            events
            {
                e0 { t 0; rate 0; }
                e1 { t 0.05; rate 0; }
                e2 { t 0.05; rate 0.002; }
                e3 { t 0.5; rate 0.002; }
            }
        }
    }"""

# =========================== main declared case ============================
rc, out_main = run_text(BASE)
ok("declared case ran", rc == 0, f"rc={rc}")
frames, worst = check_case(out_main, NODES, PIPES, "main", steady=True,
                           press_sched={"A": PRESS_A}, inj_sched={"B": INJ_B})
f0 = frames[0]
end = frames[-1]

m = re.search(r"loopSteady residual (\S+) iterations (\d+)", out_main)
ok("main: prints the loopSteady residual and iteration count",
   m is not None, "line present" if m else "missing")
if m:
    r_printed = float(m.group(1))
    it_printed = int(m.group(2))
    ok("main: printed loopSteady residual is below the Newton gate",
       0.0 <= r_printed < 1e-11, f"{r_printed:.3e}")
    ok("main: steady pre-heat took a bounded Newton iteration count",
       1 <= it_printed < 60, f"{it_printed} iterations")

# t = 0 steady rows from printed values
wm, wc, wn = steady_row_worst(f0, press_sched={"A": PRESS_A},
                              inj_sched={"B": INJ_B})
ok("main: t=0 steady face momentum rows vanish",
   wm < 1e-10, f"max rel {wm:.3e}")
ok("main: t=0 steady cell continuity rows vanish (constant pipe flow)",
   wc < 1e-12, f"max rel {wc:.3e}")
ok("main: t=0 steady free-node balance vanishes (injection at t=0 is 0)",
   wn < 1e-10, f"max rel {wn:.3e}")
for pname, p in PIPES.items():
    qs = f0["pipes"][pname]["q"]
    ok(f"main: t=0 pipe {pname} face flows are equal along the pipe",
       max(qs) - min(qs) <= 1e-12 * max(1.0, abs(qs[0])),
       f"spread {max(qs) - min(qs):.3e}")

# independent reduced steady solve
py_nodes, py_q = steady_solve({"A": PRESS_A}, {"B": INJ_B})
worst_p = max(abs(f0["nodes"][n] - py_nodes[n]) / abs(py_nodes[n])
              for n in ("A", "B", "C", "D"))
worst_q = max(abs(f0["pipes"][pn]["q"][0] - py_q[pn])
              / max(abs(py_q[pn]), 1e-6) for pn in PIPES)
ok("main: t=0 node pressures match the independent reduced steady solve",
   worst_p < 1e-6, f"max rel {worst_p:.3e}")
ok("main: t=0 pipe flows match the independent reduced steady solve",
   worst_q < 1e-6, f"max rel {worst_q:.3e}")
worst_pc = 0.0
for pname, p in PIPES.items():
    N = p["N"]
    pa = py_nodes[p["frm"]]
    pb = py_nodes[p["to"]]
    for j, pc in enumerate(f0["pipes"][pname]["p"]):
        want = pa - (j + 0.5) / N * (pa - pb)
        worst_pc = max(worst_pc, abs(pc - want)
                       / max(abs(pb - pa), 1.0))
ok("main: t=0 cell pressures lie on the steady linear profile",
   worst_pc < 1e-6, f"max rel {worst_pc:.3e}")
ok("main: steady pre-heat replaces the linear interpolation of the "
   "declared node pressures",
   abs(f0["nodes"]["B"] - NODES["B"]["p0"]) > 1e3
   and abs(f0["nodes"]["D"] - NODES["D"]["p0"]) > 1e3,
   f"B {f0['nodes']['B']:.6g} D {f0['nodes']['D']:.6g}")

# boundary schedule and physics response in the declared case
ok("main: anchor A ends at the scheduled 4.4e5 Pa",
   abs(end["nodes"]["A"] - 4.4e5) < 1e-6, f"A {end['nodes']['A']:.6g}")
ok("main: fixed anchors stay inside the scheduled/directed values",
   end["nodes"]["C"] == 1.2e5)
ok("main: the scheduled drawdown lowers junction B below its steady t=0 value",
   end["nodes"]["B"] < f0["nodes"]["B"] - 1e3,
   f"B {f0['nodes']['B']:.6g} -> {end['nodes']['B']:.6g}")
ok("main: pipe P5 keeps its reverse flow (Q < 0)",
   end["pipes"]["P5"]["q"][0] < 0.0,
   f"Q_P5 {end['pipes']['P5']['q'][0]:.6g}")

# =========================== steady-only arm ==============================
steady_only = loop_with("    steadyInit true;")
ok("steady-only variant built", steady_only != BASE)
rc, out_so = run_text(steady_only)
ok("steady-only arm ran", rc == 0, f"rc={rc}")
frames_so, _ = check_case(out_so, NODES, PIPES, "steady-only", steady=True)
same = True
for f in frames_so[1:]:
    if f["nodes"] != frames_so[0]["nodes"]:
        same = False
    for pname in PIPES:
        if f["pipes"][pname] != frames_so[0]["pipes"][pname]:
            same = False
ok("steady-only: every frame sits exactly on the steady fixed point",
   same, "all frames bit-equal to t=0" if same else "state drifted")
ok("steady-only: t=0 equals the main case's steady initial state",
   abs(frames_so[0]["nodes"]["B"] - f0["nodes"]["B"]) < 1e-9
   and abs(frames_so[0]["nodes"]["D"] - f0["nodes"]["D"]) < 1e-9
   and abs(frames_so[0]["pipes"]["P1"]["q"][0]
           - f0["pipes"]["P1"]["q"][0]) < 1e-12)
wsm, wsc, wsn = steady_row_worst(frames_so[0], press_sched={"A": PRESS_A})
ok("steady-only: steady rows vanish at t=0",
   max(wsm, wsc, wsn) < 1e-10,
   f"mom {wsm:.3e} cell {wsc:.3e} node {wsn:.3e}")

# =========================== plain keys-removed twin ======================
plain = loop_with("")
ok("plain twin built", plain != BASE
   and not re.search(r"(?m)^\s*(steadyInit|pressureSchedule|"
                     r"injectionSchedule)\b", plain))
rc, out_plain = run_text(plain)
ok("plain twin ran on the 5.538 default path", rc == 0, f"rc={rc}")
ok("plain twin prints no loopSteady line", "loopSteady" not in out_plain)
frames_p, _ = check_case(out_plain, NODES, PIPES, "plain")
ok("plain twin changes the transient vs steady pre-heat",
   abs(frames_p[0]["nodes"]["B"] - f0["nodes"]["B"]) > 1e3,
   f"B {frames_p[0]['nodes']['B']:.6g} vs {f0['nodes']['B']:.6g}")

# explicit steadyInit false must be byte-identical to the key-absent case
explicit_off = loop_with("    steadyInit false;")
ok("explicit-off variant built", explicit_off != plain)
rc, out_off = run_text(explicit_off)
ok("explicit steadyInit false ran", rc == 0, f"rc={rc}")
ok("explicit steadyInit false is byte-identical to the key-absent case",
   out_off == out_plain, f"{len(out_off)} vs {len(out_plain)} bytes")

# =========================== pressure-only arm ============================
press_only = loop_with(PRESS_BODY)
ok("pressure-only variant built", press_only != BASE)
rc, out_po = run_text(press_only)
ok("pressure-only arm ran (linear initial state + schedule)", rc == 0,
   f"rc={rc}")
frames_po, _ = check_case(out_po, NODES, PIPES, "pressure-only",
                          press_sched={"A": PRESS_A})
ok("pressure-only: A ramps to 4.4e5 by t=0.2",
   abs(frames_po[20]["nodes"]["A"] - 4.4e5) < 1e-6,
   f"A(0.2) {frames_po[20]['nodes']['A']:.6g}")
ok("pressure-only: schedule changes the transient vs plain",
   max(abs(frames_po[-1]["nodes"][n] - frames_p[-1]["nodes"][n])
       for n in NODES) > 1e3,
   f"B {frames_po[-1]['nodes']['B']:.6g} vs plain "
   f"{frames_p[-1]['nodes']['B']:.6g}")

# =========================== injection-only arm ===========================
inj_only = loop_with("    steadyInit true;\n" + INJ_BODY)
ok("injection-only variant built", inj_only != BASE)
rc, out_io = run_text(inj_only)
ok("injection-only arm ran (steady + signed injection schedule)", rc == 0,
   f"rc={rc}")
frames_io, _ = check_case(out_io, NODES, PIPES, "injection-only", steady=True,
                          inj_sched={"B": INJ_B})
b_series = [f["nodes"]["B"] for f in frames_io]
b_so = frames_so[0]["nodes"]["B"]
ok("injection-only: injection lifts junction B above its steady pressure",
   max(b_series) > b_so + 1e3,
   f"max B {max(b_series):.6g} vs steady {b_so:.6g}")
ok("injection-only: B rises while rate=+0.001 and falls after withdrawal",
   b_series[15] > b_series[0]
   and b_series[-1] < max(b_series),
   f"B(0.15) {b_series[15]:.6g} B(0.5) {b_series[-1]:.6g}")
ok("injection-only: other junctions respond to B's injection",
   abs(frames_io[-1]["nodes"]["D"] - frames_so[-1]["nodes"]["D"]) > 10.0,
   f"D {frames_io[-1]['nodes']['D']:.6g} vs "
   f"{frames_so[-1]['nodes']['D']:.6g}")

# ====================== steady pre-heat with injection at t=0 ==============
INJ_CONST = ([0.0, 0.5], [0.001, 0.001])
const_inj = loop_with("    steadyInit true;\n" + INJ_CONST_BODY)
ok("steady+t=0 injection variant built", const_inj != BASE)
rc, out_ci = run_text(const_inj)
ok("steady+t=0 injection arm ran", rc == 0, f"rc={rc}")
frames_ci, _ = check_case(out_ci, NODES, PIPES, "steady+t0inj", steady=True,
                          inj_sched={"B": INJ_CONST})
fc = frames_ci[0]
wcm, wcc, wcn = steady_row_worst(fc, inj_sched={"B": INJ_CONST})
ok("steady+t0inj: t=0 steady free-node balance includes the t=0 injection",
   wcm < 1e-10 and wcc < 1e-12 and wcn < 1e-10,
   f"mom {wcm:.3e} cell {wcc:.3e} node {wcn:.3e}")
py_n2, py_q2 = steady_solve({}, {"B": INJ_CONST})
ok("steady+t0inj: t=0 node pressures match the independent steady solve "
   "with injection",
   max(abs(fc["nodes"][n] - py_n2[n]) / abs(py_n2[n])
       for n in NODES) < 1e-6,
   f"B {fc['nodes']['B']:.6g} vs {py_n2['B']:.6g}")
ok("steady+t0inj: t=0 pipe flows match the independent steady solve",
   max(abs(fc["pipes"][pn]["q"][0] - py_q2[pn])
       / max(abs(py_q2[pn]), 1e-6) for pn in PIPES) < 1e-6)
ok("steady+t0inj: constant injection lifts B above the injection-free steady",
   fc["nodes"]["B"] > frames_so[0]["nodes"]["B"] + 100.0,
   f"B {fc['nodes']['B']:.6g} vs {frames_so[0]['nodes']['B']:.6g}")
same_ci = True
for f in frames_ci[1:]:
    if f["nodes"] != fc["nodes"]:
        same_ci = False
    for pname in PIPES:
        if f["pipes"][pname] != fc["pipes"][pname]:
            same_ci = False
ok("steady+t0inj: constant injection leaves every frame on the fixed point",
   same_ci, "all frames bit-equal to t=0" if same_ci else "state drifted")

# =========================== duplicate-time step arm ======================
step_arm = loop_with("    steadyInit true;\n" + STEP_BODY)
ok("step-schedule variant built", step_arm != BASE)
rc, out_st = run_text(step_arm)
ok("step-schedule arm ran", rc == 0, f"rc={rc}")
frames_st, _ = check_case(out_st, NODES, PIPES, "step", steady=True,
                          inj_sched={"B": STEP_B})
ok("step arm: injection rate is at its after-value at the jump instant",
   table_at(STEP_B, 0.05) == 2.0e-3
   and table_at(STEP_B, 0.049999) == 0.0)
ok("step arm: B pressure jumps at the step and keeps rising while injecting",
   frames_st[5]["nodes"]["B"] > frames_st[4]["nodes"]["B"]
   and frames_st[10]["nodes"]["B"] > frames_st[5]["nodes"]["B"],
   f"B(0.04) {frames_st[4]['nodes']['B']:.6g} "
   f"B(0.05) {frames_st[5]['nodes']['B']:.6g} "
   f"B(0.10) {frames_st[10]['nodes']['B']:.6g}")

# =========================== loud refusals ================================
def refuse(name, text, needle):
    rc, out = run_text(text)
    ok(f"refuses {name}", rc != 0 and needle in out,
       f"rc={rc} needle={'hit' if needle in out else 'miss'}")


refuse("an unknown loopDyn key",
       loop_with("    steadyInit true;\n    bogus 1;"),
       "loopDyn declares unknown key 'bogus'")
refuse("a non-boolean steadyInit",
       loop_with("    steadyInit maybe;"),
       "key 'steadyInit' is not boolean")
closed_plain = loop_with("    steadyInit true;")
closed_plain = closed_plain.replace(
    "    A { fixedPressure 5.0e5; }",
    "    A { volume 0.6; bulkModulus 2.0e8; pressure 5.0e5; }")
closed_plain = closed_plain.replace(
    "    C { fixedPressure 1.2e5; }",
    "    C { volume 0.7; bulkModulus 2.0e8; pressure 1.2e5; }")
refuse("steadyInit true without a fixed-pressure datum",
       closed_plain,
       "steadyInit needs at least one fixed-pressure node")
refuse("pressureSchedule on a free node",
       loop_with("    pressureSchedule\n    {\n        B\n        {\n"
                 "            events\n            {\n"
                 "                e0 { t 0; p 5.0e5; }\n"
                 "            }\n        }\n    }"),
       "pressureSchedule node 'B' must be a fixed-pressure node")
refuse("injectionSchedule on a fixed-pressure node",
       loop_with("    injectionSchedule\n    {\n        A\n        {\n"
                 "            events\n            {\n"
                 "                e0 { t 0; rate 0.001; }\n"
                 "            }\n        }\n    }"),
       "injectionSchedule node 'A' must be a free node")
refuse("pressureSchedule naming an unknown node",
       loop_with("    pressureSchedule\n    {\n        Z\n        {\n"
                 "            events\n            {\n"
                 "                e0 { t 0; p 5.0e5; }\n"
                 "            }\n        }\n    }"),
       "pressureSchedule names unknown node 'Z'")
refuse("injectionSchedule naming an unknown node",
       loop_with("    injectionSchedule\n    {\n        Z\n        {\n"
                 "            events\n            {\n"
                 "                e0 { t 0; rate 0.001; }\n"
                 "            }\n        }\n    }"),
       "injectionSchedule names unknown node 'Z'")
refuse("an empty pressureSchedule block",
       loop_with("    pressureSchedule {}"),
       "pressureSchedule declares no nodes")
refuse("an empty injectionSchedule block",
       loop_with("    injectionSchedule {}"),
       "injectionSchedule declares no nodes")
refuse("an unknown key in a schedule node block",
       loop_with("    pressureSchedule\n    {\n        A\n        {\n"
                 "            events\n            {\n"
                 "                e0 { t 0; p 5.0e5; }\n"
                 "            }\n            bogus 1;\n        }\n    }"),
       "node 'A' declares unknown key 'bogus'")
refuse("a schedule node without an events table",
       loop_with("    pressureSchedule\n    {\n        A\n        {\n"
                 "        }\n    }"),
       "node 'A' needs an events table")
refuse("an empty events table",
       loop_with("    pressureSchedule\n    {\n        A\n        {\n"
                 "            events {}\n        }\n    }"),
       "node 'A' declares an empty events table")
refuse("a pressure event without t",
       loop_with("    pressureSchedule\n    {\n        A\n        {\n"
                 "            events\n            {\n"
                 "                e0 { p 5.0e5; }\n"
                 "            }\n        }\n    }"),
       "event 'e0' needs a `t` and a `p`")
refuse("a pressure event without p",
       loop_with("    pressureSchedule\n    {\n        A\n        {\n"
                 "            events\n            {\n"
                 "                e0 { t 0; }\n"
                 "            }\n        }\n    }"),
       "event 'e0' needs a `t` and a `p`")
refuse("an injection event without rate",
       loop_with("    injectionSchedule\n    {\n        B\n        {\n"
                 "            events\n            {\n"
                 "                e0 { t 0; }\n"
                 "            }\n        }\n    }"),
       "event 'e0' needs a `t` and a `rate`")
refuse("a rate key inside a pressure schedule event",
       loop_with("    pressureSchedule\n    {\n        A\n        {\n"
                 "            events\n            {\n"
                 "                e0 { t 0; p 5.0e5; rate 1; }\n"
                 "            }\n        }\n    }"),
       "event 'e0' declares unknown key 'rate'")
refuse("a pressure key inside an injection schedule event",
       loop_with("    injectionSchedule\n    {\n        B\n        {\n"
                 "            events\n            {\n"
                 "                e0 { t 0; rate 0.001; p 2; }\n"
                 "            }\n        }\n    }"),
       "event 'e0' declares unknown key 'p'")
refuse("a pressure event with a negative time",
       loop_with("    pressureSchedule\n    {\n        A\n        {\n"
                 "            events\n            {\n"
                 "                e0 { t -0.1; p 5.0e5; }\n"
                 "            }\n        }\n    }"),
       "event time must be >= 0")
refuse("an injection event with a negative time",
       loop_with("    injectionSchedule\n    {\n        B\n        {\n"
                 "            events\n            {\n"
                 "                e0 { t -0.1; rate 0.001; }\n"
                 "            }\n        }\n    }"),
       "event time must be >= 0")
refuse("pressure events out of ascending time order",
       loop_with("    pressureSchedule\n    {\n        A\n        {\n"
                 "            events\n            {\n"
                 "                e0 { t 0.2; p 5.0e5; }\n"
                 "                e1 { t 0.1; p 4.4e5; }\n"
                 "            }\n        }\n    }"),
       "events must be in ascending time order")
refuse("injection events out of ascending time order",
       loop_with("    injectionSchedule\n    {\n        B\n        {\n"
                 "            events\n            {\n"
                 "                e0 { t 0.2; rate 0.001; }\n"
                 "                e1 { t 0.1; rate 0.0; }\n"
                 "            }\n        }\n    }"),
       "events must be in ascending time order")
refuse("adaptive cfl with loopDyn",
       replace_once(BASE, "    dt 0.01;\n", "    dt 0.01;\n    cfl 0.5;\n"),
       "adaptive time controls")
refuse("checkpoint with loopDyn",
       append_block(BASE, 'checkpoint { prefix "cp"; every 5; }'),
       "checkpoint/restart is not supported")

print()
if FAILS:
    print(f"FAILED ({len(FAILS)}): " + ", ".join(FAILS))
    sys.exit(1)
print("all loopDyn drive checks passed")
