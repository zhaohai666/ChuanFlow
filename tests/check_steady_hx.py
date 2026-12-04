#!/usr/bin/env python3
"""Increment 5c (G6e): the HEAT EXCHANGER on the PASSIVE steady thermal march.

The OLGA HEATEXCHANGER card (LABEL / TYPE SETPOINT|CONTROLLED / PIPE / position
/ CAPACITY (W, signed) / TEMPERATURE (C)) is reduced here to a point duty on the
marched pipe: at one arc position the stream's temperature is driven toward a
setpoint (TYPE=setpoint, the duty capped by CAPACITY) or held at a fixed duty
(TYPE=controlled, duty = CAPACITY). The duty enters through the same
m c_p dT = Q the wall relaxation integrates, so the march stays PASSIVE: an
exchanger can only append a ` T <K>` token, never move a node pressure, rate or
dp number. Every case here re-derives the whole march in python (the pvt-table
profile is exact by construction) and pins the T token.

usage: check_steady_hx.py <steady-exe> [<transient-exe>]
"""
import math
import os
import subprocess
import sys
import tempfile

if len(sys.argv) < 2:
    raise SystemExit(__doc__)

STEADY = sys.argv[1]
TRANSIENT = sys.argv[2] if len(sys.argv) > 2 else None

fails = []


def check(name, cond, detail=""):
    print(f"{'ok:  ' if cond else 'FAIL:'} {name} {detail}")
    if not cond:
        fails.append(name)


def rel(a, b):
    return abs(a - b) / max(abs(b), 1e-300)


def near(got, want, rtol=1e-8):
    return rel(got, want) <= rtol


def churchill(re, ed):
    re = max(re, 1e-12)
    a1 = (7.0 / re) ** 0.9 + 0.27 * ed
    a = (2.457 * math.log(1.0 / a1)) ** 16.0
    b = (37530.0 / re) ** 16.0
    return 8.0 * ((8.0 / re) ** 12.0 + (a + b) ** -1.5) ** (1.0 / 12.0)


# ---- the pvt-table constant-property anchor (exact profile) ----
PVT_RHO, PVT_MU, PVT_T = 55.0, 1.2e-5, 320.0
CP = 2200.0
L, D, ROUGH = 1000.0, 0.1, 4.6e-5
NSEG = 24


def pvt_dict(decl):
    return f"""
fluid {{ pvt {{ pressure ( 1.0e5 1.0e7 ); rho ( {PVT_RHO} {PVT_RHO} );
    mu ( {PVT_MU} {PVT_MU} ); temperature {PVT_T}; }} }}
nodes {{ In {{ pressure 1.0e7; }} Outlet {{ pressure 5.0e6; }} }}
pipes {{ P {{ from In; to Outlet; length {L}; diameter {D};
    roughness {ROUGH}; elevation 0;{decl} }} }}
solve {{ maxIter 100; tol 1e-10; }}
"""


def pvt_profile(q, pin):
    area = 0.25 * math.pi * D * D
    ds = L / NSEG
    mass = PVT_RHO * q
    p = pin
    steps = []
    for _ in range(NSEG):
        v = mass / (PVT_RHO * area)
        re = PVT_RHO * v * D / PVT_MU
        f = churchill(re, ROUGH / D)
        dp = (f * ds / D) * PVT_RHO * v * v / 2.0
        pOld = p
        p -= dp
        steps.append((pOld, p))
    return steps, mass, ds


def thermal_steps_hx(steps, t0, mass, ds, u_of_seg=None, tw_of_seg=None,
                     hx=None):
    """The kernel's steadyThermalAdvance, segment by segment, plus the
    heat-exchanger duty at its resolved segment."""
    t = t0
    for i, (p_old, p_new) in enumerate(steps):
        if u_of_seg is not None and mass > 0.0:
            u = u_of_seg(i)
            if u > 0.0:
                tw = tw_of_seg(i)
                t = tw + (t - tw) * math.exp(-u * ds / (mass * CP))
        if hx is not None and hx[0] == i and mass > 0.0:
            _, cap, setpoint_k, controlled = hx
            if controlled:
                duty = cap
            else:
                duty = mass * CP * (setpoint_k - t)
                if cap > 0.0:
                    duty = min(duty, cap)
                    duty = max(duty, 0.0)
                elif cap < 0.0:
                    duty = max(duty, cap)
                    duty = min(duty, 0.0)
            t += duty / (mass * CP)
    return t


def seg_of(arc):
    seg = int(arc / L * NSEG)
    return max(0, min(NSEG - 1, seg))


def parse_pipe(stdout):
    for line in stdout.splitlines():
        toks = line.replace("[chflow]", "").split()
        if toks[:2] == ["pipe", "P"]:
            d = {}
            i = 2
            while i < len(toks) - 1:
                try:
                    float(toks[i])
                    i += 1
                    continue
                except ValueError:
                    pass
                d[toks[i]] = toks[i + 1]
                i += 2
            return d
    return {}


def strip_T(line):
    return __import__("re").sub(r" T [0-9.eE+-]+$", "", line)


def run(body, exe=None):
    with tempfile.TemporaryDirectory() as tmp:
        path = os.path.join(tmp, "t.dict")
        with open(path, "w") as fh:
            fh.write(body)
        proc = subprocess.run([exe or STEADY, path], capture_output=True,
                              text=True, cwd=tmp)
    return proc


def run_pipe(body):
    proc = run(body)
    if proc.returncode != 0:
        raise SystemExit(f"solver failed\n{proc.stdout}\n{proc.stderr}")
    return parse_pipe(proc.stdout), proc.stdout


# ---- 1. passivity: an exchanger appends only the T token ----
base, _ = run_pipe(pvt_dict(""))
check("undeclared is the isothermal march (no T token)", "T" not in base)
hx_decl = (" heatCapacity %g; heatExchanger { type controlled;"
           " capacity 1.0e6; absPosition %g; }" % (CP, L))
hxp, hxout = run_pipe(pvt_dict(hx_decl))
check("a controlled exchanger appends a T token", "T" in hxp)
# precise byte passivity on the pipe line (strip the appended T token):
base_line = [l for l in _.splitlines() if l.replace("[chflow]", "").strip().startswith("pipe P")]
hx_line = [l for l in hxout.splitlines() if l.replace("[chflow]", "").strip().startswith("pipe P")]
check("the exchanger moves no hydraulic byte (pipe line)",
      base_line and hx_line and strip_T(hx_line[0]) == base_line[0],
      f"{(hx_line[0] if hx_line else '')[-90:]}")

# ---- 2. controlled duty exact: T_out = T_in + Q / (m c_p) ----
q = float(hxp["Q"])
steps, mass, ds = pvt_profile(q, 1.0e7)
want = PVT_T + 1.0e6 / (mass * CP)
got = float(hxp["T"])
check("controlled: the T token is the booked duty / (m c_p)",
      near(got, want), f"{got:.6f} vs {want:.6f}")
check("controlled: a positive capacity heats the outlet", got > PVT_T)

# ---- 3. setpoint, unbounded: the stream lands on the target ----
sp_c = 60.0
sp_decl = (" heatCapacity %g; heatExchanger { type setpoint;"
           " temperature %g; absPosition %g; }" % (CP, sp_c, L))
spp, _ = run_pipe(pvt_dict(sp_decl))
want = sp_c + 273.15
got = float(spp["T"])
check("setpoint (unbounded): the outlet reaches the target (C->K)",
      near(got, want), f"{got:.6f} vs {want:.6f}")

# ---- 4. setpoint capped by a positive capacity ----
cap = mass * CP * 10.0  # only +10 K of authority
cap_decl = (" heatCapacity %g; heatExchanger { type setpoint;"
            " temperature 200; capacity %g; absPosition %g; }" % (CP, cap, L))
cpp, _ = run_pipe(pvt_dict(cap_decl))
want = PVT_T + 10.0
got = float(cpp["T"])
check("setpoint capped: the capacity limits the rise to +10 K",
      near(got, want), f"{got:.6f} vs {want:.6f}")

# ---- 5. direction clamp: a heating card cannot cool ----
dir_decl = (" heatCapacity %g; heatExchanger { type setpoint;"
            " temperature 10; capacity 1.0e6; absPosition %g; }" % (CP, L))
dp, _ = run_pipe(pvt_dict(dir_decl))
got = float(dp["T"])
check("direction clamp: a positive-capacity card holds a below-target stream",
      near(got, PVT_T), f"{got:.6f} vs {PVT_T:.6f}")

# ---- 6. cooling card (negative capacity) ----
cool_decl = (" heatCapacity %g; heatExchanger { type setpoint;"
             " temperature 10; capacity -1.0e6; absPosition %g; }" % (CP, L))
cp2, _ = run_pipe(pvt_dict(cool_decl))
got = float(cp2["T"])
want = PVT_T - 1.0e6 / (mass * CP)
check("cooling: a negative-capacity card cools toward the target",
      got < PVT_T and near(got, max(want, 10 + 273.15)),
      f"{got:.6f}")

# ---- 7. mid-pipe exchanger under a downstream wall ----
U_W, TW_W = 0.5, 400.0
mid_arc = 0.5 * L
mid_decl = (" heatCapacity %g; wallHeatTransfer %g; wallTemperature %g;"
            " heatExchanger { type controlled; capacity 5.0e5;"
            " absPosition %g; }" % (CP, U_W, TW_W, mid_arc))
mp, _ = run_pipe(pvt_dict(mid_decl))
want = thermal_steps_hx(steps, PVT_T, mass, ds,
                        u_of_seg=lambda i: U_W, tw_of_seg=lambda i: TW_W,
                        hx=(seg_of(mid_arc), 5.0e5, 0.0, True))
got = float(mp["T"])
check("mid-pipe duty then downstream wall: full re-derivation matches",
      near(got, want), f"{got:.6f} vs {want:.6f}")

# ---- 8. refusals ----
def refuses(label, body, want):
    rr = run(body)
    out = (rr.stdout + rr.stderr).strip()
    check(f"refused: {label}", rr.returncode != 0 and want in out,
          out.splitlines()[-1][:130] if out else "no message")


refuses("exchanger without heatCapacity",
        pvt_dict(" heatExchanger { type controlled; capacity 1e6; }"),
        "positive heatCapacity")
def hxb(inner):
    return " heatCapacity %g; heatExchanger { %s }" % (CP, inner)


refuses("controlled with a zero capacity",
        pvt_dict(hxb("type controlled; capacity 0;")),
        "zero capacity")
refuses("setpoint card with no temperature",
        pvt_dict(hxb("type setpoint;")),
        "no temperature")
refuses("a time series on the steady march",
        pvt_dict(hxb("temperature 60; time ( 0 10 );")),
        "no time axis")
refuses("a position outside the pipe",
        pvt_dict(hxb("type controlled; capacity 1e6; absPosition 2000;")),
        "outside")
refuses("an unknown exchanger key",
        pvt_dict(hxb("duty 1e6;")),
        "unknown key")

if TRANSIENT:
    HERE = os.path.dirname(os.path.abspath(__file__))
    other = open(os.path.join(HERE, "cases", "transientBetaMomentum",
                              "case.dict")).read()
    i = other.index("diameter")
    j = other.index(";", i) + 1
    rr = run(other[:j] + " heatExchanger { type controlled; capacity 1e6; };"
             + other[j:], exe=TRANSIENT)
    out = (rr.stdout + rr.stderr).strip()
    check("refused: the transient row refuses an exchanger",
          rr.returncode != 0 and "thermal parameter" in out,
          out.splitlines()[-1][:130] if out else "no message")

if fails:
    raise SystemExit(f"heat-exchanger verification FAILED: {fails}")
print("the heat exchanger is a passive point duty on the steady thermal march: "
      "a controlled card books capacity/(m c_p), a setpoint card drives to the "
      "target capped by the signed capacity, the C->K conversion and the "
      "downstream wall re-derive exactly, and every inert or out-of-scope "
      "declaration is refused")
