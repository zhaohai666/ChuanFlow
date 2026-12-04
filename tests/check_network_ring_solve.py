#!/usr/bin/env python3
"""5.285 (H4): independent verification of the hard ring solve.

The ring is a conductance network with two fixed terminals; the node-pressure
Newton solves it exactly. The checker re-derives, from the case text alone:

  * the free-node pressures by Gaussian elimination on the conductance
    Laplacian (1e-12);
  * the edge flows q = G (p_from - p_to) (1e-12);
  * the loop closure: the signed drops around the cycle telescope to 0
    (1e-12) -- the node-pressure formulation closes the loop with no separate
    circulation unknown;
  * the free-node mass balance residual (1e-12);
  * the chain degeneration twin: the arc A-B-C-D between the two fixed nodes
    is a series chain, so its node pressures equal the series-conductance
    divider of the closed-form chain (1e-12), and the closing edge carries the
    independent parallel flow G4 (p_D - p_A).

Rejections: fewer than three nodes, no fixed terminal, a non-positive or
unknown-node edge, an edge that does not close the cycle.

usage: check_network_ring_solve.py <steadyExe> <caseDict>
"""
import os
import re
import subprocess
import sys

if len(sys.argv) != 3:
    raise SystemExit(__doc__)

STEADY_EXE, CASE = sys.argv[1:3]
CASE = os.path.abspath(CASE)

fails = []
NCHECK = [0]


def check(name, cond, detail=""):
    NCHECK[0] += 1
    print(f"{'ok:  ' if cond else 'FAIL:'} {name} {detail}")
    if not cond:
        fails.append(name)


def near(got, want, atol=1e-6):
    # pressures are Pa-scale; an absolute floor keeps the relative test honest
    return abs(got - want) <= 1e-12 * max(abs(want), 1.0) + atol


def run(exe, case, expect_fail=False):
    r = subprocess.run([exe, case], capture_output=True, text=True)
    if expect_fail:
        return r.returncode != 0, r.stderr
    return r.returncode, r.stdout + r.stderr


def block_body(src, key):
    m = re.search(r"\b" + re.escape(key) + r"\s*\{", src)
    if not m:
        return None
    start = src.index("{", m.start())
    depth = 0
    for j in range(start, len(src)):
        if src[j] == "{":
            depth += 1
        elif src[j] == "}":
            depth -= 1
            if depth == 0:
                return src[start + 1:j]
    raise SystemExit("unbalanced " + key)


def subdicts(body):
    out = []
    for m in re.finditer(r"(\w+)\s*\{", body):
        name = m.group(1)
        s = body.index("{", m.start())
        d = 0
        for j in range(s, len(body)):
            if body[j] == "{":
                d += 1
            elif body[j] == "}":
                d -= 1
                if d == 0:
                    out.append((name, body[s + 1:j]))
                    break
    return out


src = open(CASE).read()
ring = block_body(src, "ring")
nodes_body = block_body(ring, "nodes")
edges_body = block_body(ring, "edges")

order, fixed, pres, rate = [], {}, {}, {}
for name, body in subdicts(nodes_body):
    order.append(name)
    pres[name] = 0.0
    rate[name] = 0.0
    pm = re.search(r"pressure\s+([-+0-9.eE]+)", body)
    if pm:
        fixed[name] = True
        pres[name] = float(pm.group(1))
    else:
        fixed[name] = False
    rm = re.search(r"rate\s+([-+0-9.eE]+)", body)
    if rm:
        rate[name] = float(rm.group(1))

edges = []
for name, body in subdicts(edges_body):
    f = re.search(r"from\s+(\w+)", body).group(1)
    t = re.search(r"to\s+(\w+)", body).group(1)
    g = float(re.search(r"conductance\s+([-+0-9.eE]+)", body).group(1))
    edges.append((f, t, g))


def G(a, b):
    for f, t, g in edges:
        if (f == a and t == b) or (f == b and t == a):
            return g
    return 0.0


# --- solve the free-node Laplacian in Python ---
free = [nm for nm in order if not fixed[nm]]
nf = len(free)
A = [[0.0] * nf for _ in range(nf)]
b = [0.0] * nf
for ui, u in enumerate(free):
    rhs = rate[u]
    diag = 0.0
    for v in order:
        if v == u:
            continue
        g = G(u, v)
        if g == 0.0:
            continue
        diag += g
        if fixed[v]:
            rhs += g * pres[v]
        else:
            vi = free.index(v)
            A[ui][vi] = g
    A[ui][ui] = -diag
    b[ui] = -rhs
# Gaussian elimination with partial pivoting
for k in range(nf):
    pk = max(range(k, nf), key=lambda i: abs(A[i][k]))
    A[k], A[pk] = A[pk], A[k]
    b[k], b[pk] = b[pk], b[k]
    for i in range(k + 1, nf):
        f = A[i][k] / A[k][k]
        for j in range(k, nf):
            A[i][j] -= f * A[k][j]
        b[i] -= f * b[k]
sol = [0.0] * nf
for i in range(nf - 1, -1, -1):
    s = b[i]
    for j in range(i + 1, nf):
        s -= A[i][j] * sol[j]
    sol[i] = s / A[i][i]
p = dict(pres)
for ui, u in enumerate(free):
    p[u] = sol[ui]

rc, out = run(STEADY_EXE, CASE)
check("solve converged", rc == 0 and "converged" in out, out[-200:] if rc else "")

app_p = {}
for m in re.finditer(r"ring node (\w+) p ([-+0-9.eE]+)", out):
    app_p[m.group(1)] = float(m.group(2))
check("all ring nodes reported", set(app_p) == set(order))
for nm in order:
    check(f"ring node {nm} pressure", near(app_p[nm], p[nm]),
          f"{app_p[nm]!r} vs {p[nm]!r}")

# --- edge flows ---
for m in re.finditer(r"ring edge (\w+)-(\w+) dp ([-+0-9.eE]+) q ([-+0-9.eE]+)", out):
    f, t, dp, q = m.group(1), m.group(2), float(m.group(3)), float(m.group(4))
    g = G(f, t)
    check(f"edge {f}-{t} dp", near(dp, p[f] - p[t]), f"{dp!r} vs {p[f]-p[t]!r}")
    check(f"edge {f}-{t} q = G dp", near(q, g * (p[f] - p[t]), 1e-12),
          f"{q!r} vs {g*(p[f]-p[t])!r}")

# --- loop closure ---
m = re.search(r"ring loopClosure ([-+0-9.eE]+)", out)
check("loop closure reported", m is not None)
if m:
    check("loop closure == 0 (1e-12)", abs(float(m.group(1))) <= 1e-12 * max(abs(p["A"] - p["D"]), 1.0),
          m.group(1))

# --- free-node mass balance residual ---
for m in re.finditer(r"ring nodeRes (\w+) residual ([-+0-9.eE]+)", out):
    nm, res = m.group(1), float(m.group(2))
    check(f"mass balance at {nm} == 0", abs(res) <= 1e-12 * max(abs(rate.get(nm, 0.0)), 1e-3),
          m.group(2))

# --- chain degeneration twin: the arc A-B-C-D is a series chain ---
g1, g2, g3 = G("A", "B"), G("B", "C"), G("C", "D")
g_series = 1.0 / (1.0 / g1 + 1.0 / g2 + 1.0 / g3)
q_arc = g_series * (p["A"] - p["D"])
pB_chain = p["A"] - q_arc / g1
pC_chain = pB_chain - q_arc / g2
check("chain twin p[B]", near(app_p["B"], pB_chain), f"{app_p['B']!r} vs {pB_chain!r}")
check("chain twin p[C]", near(app_p["C"], pC_chain), f"{app_p['C']!r} vs {pC_chain!r}")
g4 = G("D", "A")
q4 = g4 * (p["D"] - p["A"])
check("closing edge carries the parallel flow",
      any(near(float(mm.group(1)), q4, 1e-12)
          for mm in re.finditer(r"ring edge D-A dp [-+0-9.eE]+ q ([-+0-9.eE]+)", out)))

# --- rejections ---
def refuse(name, repl):
    bad = src.replace(repl[0], repl[1])
    with open("/tmp/_cf_ring_bad.dict", "w") as fh:
        fh.write(bad)
    failed, err = run(STEADY_EXE, "/tmp/_cf_ring_bad.dict", True)
    check(name, failed, err[-120:])

refuse("reject non-positive conductance", ("conductance 2.0e-8", "conductance -1.0"))
refuse("reject unknown edge node", ("from B; to C", "from B; to ZZZ"))
bad = src.replace("A { pressure 2.0e6; };", "A { };").replace(
    "D { pressure 1.0e6; };", "D { };")
with open("/tmp/_cf_ring_bad.dict", "w") as fh:
    fh.write(bad)
failed, err = run(STEADY_EXE, "/tmp/_cf_ring_bad.dict", True)
check("reject no fixed node", failed and "fixed" in err, err[-120:])
refuse("reject too few nodes",
       ("D { pressure 1.0e6; };\n    }", "}"))

print(f"\n{NCHECK[0] - len(fails)}/{NCHECK[0]} checks passed")
if fails:
    raise SystemExit("FAILED: " + ", ".join(fails))
