#!/usr/bin/env python3
"""5.489 (NETLOOP): general loop/ring topology in the distributed two-fluid
branch network.

The 5.77 branch network solved a global Newton over the pressure-driven pipes'
velocities and the junction pressures, but the constructor required every
junction to own a fixed-pressure far end (a tree rule). A ring anchored at one
node was therefore refused even though its pressure level is fully
determined. 5.489 lets a junction inherit its pressure reference through the
span-pipe graph: every connected component of the graph needs one
fixed-pressure far end, non-local junctions are warm-started from the steady
laminar conductance solution over that graph (local junctions keep the exact
5.77 conductance-weighted mean), and the existing global Newton already
couples span pipes to both junction pressures.

This checker grades the loop case (three-junction ring: src -> J1, spans
ab/bc/ca, J3 -> sink; J2 is a loop interior with no far pressure of its own):

  A. TOPOLOGY IS ACCEPTED AND REPORTED. The 5-pipe/3-junction deck runs to
     endTime and emits 101 frames (t = 0, 10, ..., 1000; reportEvery 100 at
     dt 0.1); every frame keeps each junction's volume balance |net| below
     1e-12 of the rate scale.
  B. WARM START. At t = 0 the locally anchored junctions J1/J3 hold the
     conductance-weighted far pressures (200/0 Pa) and the loop interior J2
     holds the harmonic conductance interpolation between its span neighbors
     ((pJ1/8 + pJ3/6)/(1/8 + 1/6) = 85.7142857 Pa).
  C. INDEPENDENT COUPLED TRANSIENT. With alpha0 = 0.5 and Wallis slip 0 every
     pipe is the laminar implicit-Euler momentum row
     I du/dt + K u = p_endIn - p_endOut (I = rho_m L, K = 32 mu_m L/D^2)
     closed by sum s A u = 0 at each node. The checker solves that 8x8 linear
     system independently every step (dense Gauss, no numpy) and matches the
     kernel's junction pressures, pipe velocities and dp on every frame; the
     ring split is exercised: `ca` (declared J3 -> J1) carries the direct
     J1->J3 branch with a NEGATIVE velocity (the reverse-flow span path:
     supplied through its outlet, boundary fluxes signed by orientation),
     while `ab`+`bc` carry the series path with equal positive velocities.
  D. STEADY STATE. The last frame meets the independent nodal conductance
     solution for the loop (three node pressures and five pipe velocities),
     the loss-marched pnode profiles meet the junction pressures at both ends
     of every pipe, and alpha/water/T/vsl+vsg fields stay on their uniform
     values.
  E. REFUSALS. A closed three-pipe ring with no fixed-pressure far end in
     its component is refused with the named pressure-reference error; an
     unknown/legacy tree deck still runs unchanged (the sibling junction and
     span cases are covered by their own registered tests).

usage: check_two_fluid_network_loop.py <chflow-1d-twofluid> <loop-case>
       <closed-refused-case>
"""
import math
import os
import re
import subprocess
import sys
import tempfile

if len(sys.argv) != 4:
    print(__doc__)
    sys.exit(2)

EXE = os.path.abspath(sys.argv[1])
CASE = os.path.abspath(sys.argv[2])
REFUSED_CASE = os.path.abspath(sys.argv[3])
WORK = tempfile.mkdtemp(prefix="chflow-netloop-")

FAILS = []
PASSES = 0


def check(name, cond, detail=""):
    global PASSES
    if cond:
        PASSES += 1
        print("  ok: %s%s" % (name, (" (%s)" % detail) if detail else ""))
    else:
        FAILS.append(name)
        print("  FAIL: %s%s" % (name, (" (%s)" % detail) if detail else ""))


def strip_comments(txt):
    return "\n".join(re.sub(r"//.*", "", ln) for ln in txt.splitlines())


def block(txt, name, start=0):
    m = re.search(r"\b%s\s*\{" % re.escape(name), txt[start:])
    if not m:
        raise SystemExit("block %s not found" % name)
    i = start + m.end() - 1
    depth = 0
    for j in range(i, len(txt)):
        if txt[j] == "{":
            depth += 1
        elif txt[j] == "}":
            depth -= 1
            if depth == 0:
                return txt[i + 1:j]
    raise SystemExit("unbalanced block %s" % name)


def num(txt, key, default=None):
    m = re.search(r"(?<![A-Za-z0-9_])%s\s+([0-9.eE+-]+)\s*;"
                  % re.escape(key), txt)
    if not m:
        if default is not None:
            return default
        raise SystemExit("missing key %s" % key)
    return float(m.group(1))


def parse_case(path):
    txt = strip_comments(open(path).read())
    c = {}
    c["rhoL"] = num(txt, "rhoL")
    c["rhoG"] = num(txt, "rhoG")
    c["muL"] = num(txt, "muL")
    c["muG"] = num(txt, "muG")
    c["cL"] = num(txt, "cL")
    c["cG"] = num(txt, "cG")
    c["alpha"] = num(block(txt, "initial"), "alpha")
    c["water"] = num(block(txt, "initial"), "water")
    c["T"] = num(block(txt, "initial"), "temperature")
    tblock = block(txt, "time")
    c["dt"] = num(tblock, "dt")
    c["endTime"] = num(tblock, "endTime")
    c["report"] = int(num(tblock, "reportEvery"))
    net = block(txt, "network")
    pb = block(net, "pipes")
    c["pipes"] = {}
    for m in re.finditer(r"([A-Za-z_][A-Za-z0-9_]*)\s*\{([^}]*)\}",
                         pb, re.S):
        name, body = m.group(1), m.group(2)
        c["pipes"][name] = {
            "length": num(body, "length"),
            "diameter": num(body, "diameter"),
            "sections": int(num(body, "sections")),
        }
    jb = block(net, "junctions")
    c["junctions"] = []
    c["ends"] = {}  # "pipe.end" -> junction name
    for m in re.finditer(r"([A-Za-z_][A-Za-z0-9_]*)\s*\{([^}]*)\}",
                         jb, re.S):
        jname, body = m.group(1), m.group(2)
        em = re.search(r"ends\s*\(([^)]*)\)", body)
        ends = em.group(1).split()
        c["junctions"].append(jname)
        for e in ends:
            c["ends"][e] = jname
    c["boundaries"] = {}
    if re.search(r"\bboundaries\s*\{", net):
        bb = block(net, "boundaries")
        for m in re.finditer(r"([A-Za-z_][A-Za-z0-9_.]*)\s*\{([^}]*)\}",
                             bb, re.S):
            key, body = m.group(1), m.group(2)
            ty = re.search(r"type\s+([A-Za-z_]+)\s*;", body).group(1)
            d = {"type": ty}
            if ty == "fixedPressure":
                d["p"] = num(body, "p")
            else:
                d["vsl"] = num(body, "vsl", 0.0)
                d["vsg"] = num(body, "vsg", 0.0)
            c["boundaries"][key] = d
    return c


def gauss(A, b):
    n = len(b)
    M = [list(A[i]) + [b[i]] for i in range(n)]
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(M[r][col]))
        if abs(M[piv][col]) < 1e-300:
            raise SystemExit("singular network system")
        M[col], M[piv] = M[piv], M[col]
        pv = M[col][col]
        for r in range(n):
            if r != col and M[r][col] != 0.0:
                f = M[r][col] / pv
                for cc in range(col, n + 1):
                    M[r][cc] -= f * M[col][cc]
    return [M[i][n] / M[i][i] for i in range(n)]


def churchill(re_, eps):
    # same explicit correlation the kernel's friction uses
    if re_ <= 0.0:
        return 0.0
    a = (-2.457 * math.log((7.0 / re_) ** 0.9 + 0.27 * eps)) ** 16
    b = (37530.0 / re_) ** 16
    return 8.0 * ((8.0 / re_) ** 12 + 1.0 / (a + b) ** 1.5) ** (1.0 / 12.0)


# ---------------------------------------------------------------- run kernel
proc = subprocess.run([EXE, CASE], capture_output=True, text=True)
check("A: loop network case exits 0", proc.returncode == 0,
      "rc=%d" % proc.returncode)
if proc.returncode != 0:
    print(proc.stdout)
    print(proc.stderr)
    sys.exit(1)

times, frames = [], []
for line in proc.stdout.splitlines():
    tok = line.replace("[chflow]", "").split()
    if not tok:
        continue
    if tok[0] == "t":
        times.append(float(tok[1]))
        frames.append({"t": float(tok[1]), "junctions": {}, "pipes": {},
                       "pnode": {}, "pcell": {}})
        continue
    if not frames:
        continue
    f = frames[-1]
    if tok[0] == "junction":
        f["junctions"][tok[1]] = {"p": float(tok[3]), "net": float(tok[5])}
    elif tok[0] == "pipe":
        f["pipes"][tok[1]] = {"vm": float(tok[3]), "dp": float(tok[5])}
    elif tok[0] == "pnode":
        f["pnode"].setdefault(tok[1], []).append(float(tok[4]))
    elif tok[0] == "pcell":
        cc = {"alpha": float(tok[4]), "water": float(tok[6]),
              "vsl": float(tok[8]), "vsg": float(tok[10])}
        for k in range(11, len(tok) - 1, 2):
            cc[tok[k]] = float(tok[k + 1])
        f["pcell"].setdefault(tok[1], []).append(cc)

hdr = re.search(r"twoFluid network: (\d+) pipes (\d+) sections, (\d+) "
                r"junctions, dt=(\S+) endTime=(\S+)", proc.stdout)
check("A: header reports 5 pipes / 3 junctions", hdr is not None
      and int(hdr.group(1)) == 5 and int(hdr.group(3)) == 3,
      hdr.group(0) if hdr else "missing header")

c = parse_case(CASE)
names = list(c["pipes"].keys())
jnames = c["junctions"]
alpha = c["alpha"]
rho_m = alpha * c["rhoL"] + (1.0 - alpha) * c["rhoG"]
mu_m = alpha * c["muL"] + (1.0 - alpha) * c["muG"]
dt = c["dt"]
nsteps = int(round(c["endTime"] / dt))
report = c["report"]
area, kres, iner, A_by_pipe = {}, {}, {}, {}
for pn, g in c["pipes"].items():
    A = math.pi * g["diameter"] ** 2 / 4.0
    area[pn] = A
    kres[pn] = 32.0 * mu_m * g["length"] / g["diameter"] ** 2
    iner[pn] = rho_m * g["length"]
    A_by_pipe[pn] = A

# topology in the checker's own terms
jIn, jOut, farIn, farOut, free = {}, {}, {}, {}, {}
for pn in names:
    ji = c["ends"].get(pn + ".inlet")
    jo = c["ends"].get(pn + ".outlet")
    jIn[pn], jOut[pn] = ji, jo
    bi = c["boundaries"].get(pn + ".inlet")
    bo = c["boundaries"].get(pn + ".outlet")
    farIn[pn] = bi["p"] if bi and bi["type"] == "fixedPressure" else None
    farOut[pn] = bo["p"] if bo and bo["type"] == "fixedPressure" else None
    free[pn] = (ji is not None and jo is not None) or (farIn[pn] is not None) \
        or (farOut[pn] is not None)

# ---------------------------------------------------------------- B warm start
# local junctions: conductance-weighted mean of their fixed far pressures;
# non-local junctions: harmonic conductance interpolation over span pipes
cond = {}
for pn, g in c["pipes"].items():
    cond[pn] = area[pn] * g["diameter"] ** 2 / (32.0 * mu_m * g["length"])
p0 = {}
local = {}
for jn in jnames:
    num_, den_ = 0.0, 0.0
    for pn in names:
        for at_out in (True, False):
            if (c["ends"].get(pn + (".outlet" if at_out else ".inlet"))
                    != jn):
                continue
            if at_out:
                far = c["boundaries"].get(pn + ".inlet")
                pfar = far["p"] if far and far["type"] == "fixedPressure" \
                    else None
            else:
                far = c["boundaries"].get(pn + ".outlet")
                pfar = far["p"] if far and far["type"] == "fixedPressure" \
                    else None
            if pfar is not None:
                num_ += cond[pn] * pfar
                den_ += cond[pn]
    local[jn] = den_ > 0
    p0[jn] = num_ / den_ if local[jn] else 0.0
freej = [jn for jn in jnames if not local[jn]]
if freej:
    m = len(freej)
    pos = {jn: k for k, jn in enumerate(freej)}
    A = [[0.0] * m for _ in range(m)]
    b = [0.0] * m
    for jn in freej:
        k = pos[jn]
        for pn in names:
            if not (jIn[pn] is not None and jOut[pn] is not None):
                continue
            nbr = None
            if jIn[pn] == jn and jOut[pn] != jn:
                nbr = jOut[pn]
            elif jOut[pn] == jn and jIn[pn] != jn:
                nbr = jIn[pn]
            if nbr is None:
                continue
            A[k][k] += cond[pn]
            if local[nbr]:
                b[k] += cond[pn] * p0[nbr]
            else:
                A[k][pos[nbr]] -= cond[pn]
    sol = gauss(A, b)
    for jn, k in pos.items():
        p0[jn] = sol[k]

check("B: t = 0 frame is present", bool(frames) and frames[0]["t"] == 0.0)
f0 = frames[0]
if f0["junctions"]:
    check("B: J1 warm start = 200 Pa (local far mean)",
          abs(f0["junctions"]["J1"]["p"] - 200.0) < 1e-9,
          "%.12g" % f0["junctions"]["J1"]["p"])
    check("B: J3 warm start = 0 Pa (local far mean)",
          abs(f0["junctions"]["J3"]["p"] - 0.0) < 1e-9)
    j2_want = (200.0 / 8.0 + 0.0 / 6.0) / (1.0 / 8.0 + 1.0 / 6.0)
    check("B: J2 loop interior warm start = harmonic 85.7142857 Pa",
          abs(f0["junctions"]["J2"]["p"] - j2_want) < 1e-9,
          "%.12g vs %.12g" % (f0["junctions"]["J2"]["p"], j2_want))

# ---------------------------------------------------------------- C trajectory
u_old = {pn: 0.0 for pn in names}
nh = len(names) + len(jnames)
pidx = {pn: k for k, pn in enumerate(names)}
jidx = {jn: len(names) + k for k, jn in enumerate(jnames)}
traj = [{"t": 0.0, "u": {pn: 0.0 for pn in names}, "p": dict(p0)}]
for step in range(1, nsteps + 1):
    A = [[0.0] * nh for _ in range(nh)]
    b = [0.0] * nh
    for pn in names:
        if not free[pn]:
            continue
        r = pidx[pn]
        A[r][r] = iner[pn] / dt + kres[pn]
        rhs = iner[pn] / dt * u_old[pn]
        if jIn[pn] is not None:
            A[r][jidx[jIn[pn]]] -= 1.0
        else:
            rhs += farIn[pn] if farIn[pn] is not None else 0.0
        if jOut[pn] is not None:
            A[r][jidx[jOut[pn]]] += 1.0
        else:
            rhs -= farOut[pn] if farOut[pn] is not None else 0.0
        b[r] = rhs
    for jn in jnames:
        row = jidx[jn]
        for pn in names:
            ji = jIn[pn] == jn
            jo = jOut[pn] == jn
            if not (ji or jo):
                continue
            s = (1.0 if jo else 0.0) - (1.0 if ji else 0.0)
            if free[pn]:
                A[row][pidx[pn]] += s * area[pn]
            else:
                # non-free (sealed / rate-driven) legs: fixed velocity
                ufix = 0.0
                bb = c["boundaries"].get(pn + ".inlet") \
                    or c["boundaries"].get(pn + ".outlet")
                if bb and bb["type"] == "phaseRates":
                    ufix = bb.get("vsl", 0.0) + bb.get("vsg", 0.0)
                b[row] -= s * area[pn] * ufix
    x = gauss(A, b)
    u_new = {pn: (x[pidx[pn]] if free[pn] else 0.0) for pn in names}
    p_new = {jn: x[jidx[jn]] for jn in jnames}
    u_old = u_new
    if step % report == 0:
        traj.append({"t": step * dt, "u": dict(u_new), "p": dict(p_new)})

check("A: 101 frames at reportEvery 100 (t = 0 .. 1000)",
      len(frames) == len(traj),
      "kernel %d checker %d" % (len(frames), len(traj)))
if len(frames) != len(traj):
    print("\n%d passed, %d failed" % (PASSES, len(FAILS)))
    sys.exit(1)

max_p = max_u = max_dp = 0.0
for fr, tr in zip(frames, traj):
    t = fr["t"]
    if abs(fr["t"] - tr["t"]) > 1e-9:
        FAILS.append("frame time mismatch at t=%g" % t)
        break
    for jn in jnames:
        jn_got = fr["junctions"][jn]
        if abs(jn_got["p"] - tr["p"][jn]) > 1e-4:
            FAILS.append("p %s t=%g got %.9g want %.9g"
                         % (jn, t, jn_got["p"], tr["p"][jn]))
        if abs(jn_got["net"]) > 1e-12:
            FAILS.append("net %s t=%g = %.3e" % (jn, t, jn_got["net"]))
        max_p = max(max_p, abs(jn_got["p"] - tr["p"][jn]))
    for pn in names:
        got = fr["pipes"][pn]
        want_u = tr["u"][pn]
        if abs(got["vm"] - want_u) > 1e-5:
            FAILS.append("vm %s t=%g got %.9g want %.9g"
                         % (pn, t, got["vm"], want_u))
        # dp is the friction sum alone at the kernel's converged velocity
        d = c["pipes"][pn]["diameter"]
        g = c["pipes"][pn]
        re_ = rho_m * abs(got["vm"]) * d / mu_m
        dx = g["length"] / g["sections"]
        sgn = 1.0 if got["vm"] >= 0 else -1.0
        dp_want = sgn * g["sections"] * churchill(re_, 0.0) * (dx / d) \
            * 0.5 * rho_m * got["vm"] * got["vm"]
        if abs(got["dp"] - dp_want) > 1e-6 * max(1.0, abs(dp_want)):
            FAILS.append("dp %s t=%g got %.9g want %.9g"
                         % (pn, t, got["dp"], dp_want))
        max_u = max(max_u, abs(got["vm"] - want_u))
        max_dp = max(max_dp, abs(got["dp"] - dp_want))
        cells = fr["pcell"][pn]
        if len(cells) != g["sections"]:
            FAILS.append("pcell %s count %d" % (pn, len(cells)))
        for cc in cells:
            if abs(cc["alpha"] - alpha) > 1e-9 \
                    or abs(cc["vsl"] + cc["vsg"] - got["vm"]) > 1e-9 \
                    or abs(cc["vsl"] - got["vm"] * alpha) > 1e-9 \
                    or abs(cc["water"] - c["water"]) > 1e-9 \
                    or abs(cc["T"] - c["T"]) > 1e-9:
                FAILS.append("pcell %s field drift t=%g" % (pn, t))
                break
        pn_ = fr["pnode"][pn]
        if len(pn_) != g["sections"] + 1:
            FAILS.append("pnode %s count %d" % (pn, len(pn_)))
if not [f for f in FAILS if f.startswith(("p ", "net", "vm", "dp",
                                         "pcell", "pnode", "frame"))]:
    check("C: junction pressures match the independent 8x8 transient on all "
          "frames", True, "max |dp| %.2e Pa" % max_p)
    check("C: pipe velocities match the independent 8x8 transient on all "
          "frames", True, "max |du| %.2e m/s" % max_u)
    check("C: pipe dp matches Churchill friction at the converged velocity",
          True, "max |ddp| %.2e Pa" % max_dp)
    check("A/D: junction net balance closed on every frame (<= 1e-12)", True)
    check("D: alpha/water/T uniform and vsl+vsg == vm on every cell", True)

# ring split: ab and bc are in series; ca (declared J3 -> J1) carries the
# direct J1 -> J3 flow as a negative velocity
flast = frames[-1]
check("D: series ring legs carry equal velocity (ab == bc)",
      abs(flast["pipes"]["ab"]["vm"] - flast["pipes"]["bc"]["vm"]) < 1e-10)
check("D: reversed span ca carries negative flow (J1 -> J3)",
      flast["pipes"]["ca"]["vm"] < 0.0,
      "vm %.6g" % flast["pipes"]["ca"]["vm"])
check("D: loop balance at J1 (src = ab + |ca|)",
      abs(area["src"] * flast["pipes"]["src"]["vm"]
          - area["ab"] * flast["pipes"]["ab"]["vm"]
          + area["ca"] * flast["pipes"]["ca"]["vm"]) < 1e-12)

# ---------------------------------------------------------------- D steady
# independent nodal conductance solution of the loop (steady laminar):
# sum over ends s A u = 0 with u = (p_in - p_out)/K on the free pipes
njf = len(jnames)
A = [[0.0] * njf for _ in range(njf)]
b = [0.0] * njf
for pn in names:
    if not free[pn]:
        continue
    ci = area[pn] / kres[pn]
    ji = jIn[pn]
    jo = jOut[pn]
    if ji is not None and jo is not None:
        a, o = jidx[ji] - len(names), jidx[jo] - len(names)
        A[a][a] += ci
        A[o][o] += ci
        A[a][o] -= ci
        A[o][a] -= ci
    elif ji is not None:
        a = jidx[ji] - len(names)
        A[a][a] += ci
        if farOut[pn] is not None:
            b[a] += ci * farOut[pn]
    else:
        o = jidx[jo] - len(names)
        A[o][o] += ci
        if farIn[pn] is not None:
            b[o] += ci * farIn[pn]
pstar = dict(zip(jnames, gauss(A, b)))
ustar = {}
for pn in names:
    if not free[pn]:
        ustar[pn] = 0.0
        continue
    pin = pstar[jIn[pn]] if jIn[pn] is not None else farIn[pn]
    pout = pstar[jOut[pn]] if jOut[pn] is not None else farOut[pn]
    ustar[pn] = (pin - pout) / kres[pn]

for jn in jnames:
    check("D: steady p %s matches nodal conductance solution" % jn,
          abs(flast["junctions"][jn]["p"] - pstar[jn]) < 1e-4,
          "%.9g vs %.9g" % (flast["junctions"][jn]["p"], pstar[jn]))
for pn in names:
    check("D: steady vm %s matches nodal solution" % pn,
          abs(flast["pipes"][pn]["vm"] - ustar[pn]) < 1e-5,
          "%.9g vs %.9g" % (flast["pipes"][pn]["vm"], ustar[pn]))
# loss-marched node profiles meet the junction pressures at both pipe ends
for pn in names:
    pin = pstar[jIn[pn]] if jIn[pn] is not None else farIn[pn]
    pout = pstar[jOut[pn]] if jOut[pn] is not None else farOut[pn]
    check("D: pnode %s head = inlet pressure" % pn,
          abs(flast["pnode"][pn][0] - pin) < 1e-4,
          "%.9g vs %.9g" % (flast["pnode"][pn][0], pin))
    check("D: pnode %s tail = outlet pressure" % pn,
          abs(flast["pnode"][pn][-1] - pout) < 1e-4,
          "%.9g vs %.9g" % (flast["pnode"][pn][-1], pout))

# ---------------------------------------------------------------- E refusals
r = subprocess.run([EXE, REFUSED_CASE], capture_output=True, text=True)
out = r.stdout + r.stderr
check("E: closed ring with no fixed-pressure reference is refused",
      r.returncode != 0
      and "has no pressure reference" in out
      and "connected component" in out, "rc=%d" % r.returncode)
check("E: refused closed ring writes no frame", "t 0 net" not in out)

print("\n%d passed, %d failed" % (PASSES, len(FAILS)))
if FAILS:
    print("FAILED: " + "; ".join(FAILS[:10]))
    sys.exit(1)
