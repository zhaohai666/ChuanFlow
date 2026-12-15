#!/usr/bin/env python3
"""5.476 (OLGA-keys / WALL group): the steady wall{} honest subset.

The pipe-level `wall{}` block carries the public subset of the OLGA WALL
group, resolved against a case-level `materials{}` table (zero built-in
material library):
  * THICKNESS / MATERIAL : a cylindrical layer stack priced through the same
    series conductance the insulation{} block uses,
      U = 1 / ( sum_i ln(r_{i+1}/r_i) / (2 pi k_i) ),  r_0 = D/2,
    with each layer's conductivity looked up by name in materials{}.
  * KAPPA / ELASTIC : radial flexibility dA/A per Pa. KAPPA overrides; with
    ELASTIC ON and no KAPPA the public thin-wall hoop relation
    kappa = D / (E t) of ONE homogeneous layer is used, and the steady
    hydraulics prices A(p) = A0 (1 + kappa pMean) to a fixed point. With
    ELASTIC OFF / absent, A is the declared bore and every number is the
    pre-5.476 trace bit for bit.
  * POWER / POWERCONTROL : a distributed electric wall source (W/m) added to
    the steady thermal march after the wall relaxation and before any heat
    exchanger (m c_p dT = P ds). POWERCONTROL accepts OFF only; a closed
    power loop is a recorded boundary.
Every number below is re-derived in Python from the case text and the printed
pipe / thermal / wallOut lines; the stack U is shown equal to the explicit
wallHeatTransfer trace, and every malformed or out-of-scope declaration is
refused loudly.

usage: check_kernel_wall.py <steady> <transient> <wall_case>
"""
import math
import os
import subprocess
import sys
import tempfile

if len(sys.argv) != 4:
    raise SystemExit(__doc__)

STEADY, TRANSIENT, CASE = sys.argv[1:4]

PVT_RHO, PVT_MU, PVT_T = 55.0, 1.2e-5, 320.0
CP = 2200.0
L, D, ROUGH = 1000.0, 0.1, 4.6e-5
NSEG = 24
TW = 280.0

checks = []


def check(name, ok, note=""):
    checks.append((name, bool(ok), note))


def run_text(text, exe=STEADY):
    fd, path = tempfile.mkstemp(suffix=".dict")
    try:
        with os.fdopen(fd, "w") as f:
            f.write(text)
        return subprocess.run([exe, path], capture_output=True, text=True)
    finally:
        os.unlink(path)


def run(path, exe=STEADY):
    return subprocess.run([exe, path], capture_output=True, text=True)


def near(a, b, tol=1e-8):
    return abs(a - b) <= tol * max(1.0, abs(a), abs(b))


def churchill(re, ed):
    re = max(re, 1e-12)
    a1 = (7.0 / re) ** 0.9 + 0.27 * ed
    a = (2.457 * math.log(1.0 / a1)) ** 16.0
    b = (37530.0 / re) ** 16.0
    return 8.0 * ((8.0 / re) ** 12.0 + (a + b) ** -1.5) ** (1.0 / 12.0)


def pvt_case(decl, mats=""):
    return f"""
fluid {{ pvt {{ pressure ( 1.0e5 1.0e7 ); rho ( {PVT_RHO} {PVT_RHO} );
    mu ( {PVT_MU} {PVT_MU} ); temperature {PVT_T}; }} }}
{mats}
nodes {{ In {{ pressure 1.0e7; }} Out {{ pressure 5.0e6; }} }}
pipes {{ P {{ from In; to Out; length {L}; diameter {D};
    roughness {ROUGH}; elevation 0; {decl} }} }}
solve {{ maxIter 100; tol 1e-10; }}
"""


MATS = f"materials {{ steel {{ conductivity 45.0; emod 2.1e11; }} }}"


def tokens(line):
    return line.replace("[chflow]", "").split()


def parse_output(stdout):
    out = {"pipe": {}, "wall": {}, "thermal": [], "pt": [], "u": None}
    for raw in stdout.splitlines():
        t = tokens(raw)
        if not t:
            continue
        if t[:2] == ["pipe", "P"]:
            d = {}
            i = 2
            while i < len(t) - 1:
                try:
                    float(t[i])
                    i += 1
                    continue
                except ValueError:
                    pass
                d[t[i]] = t[i + 1]
                i += 2
            out["pipe"] = d
        elif t[0] == "wallOut" and len(t) > 1 and t[1] == "P":
            d = {}
            i = 2
            while i < len(t) - 1:
                if t[i] == "elastic":
                    d["elastic"] = t[i + 1]
                else:
                    d[t[i]] = float(t[i + 1])
                i += 2
            out["wall"] = d
        elif t[:2] == ["thermal", "P"]:
            if len(t) > 2 and t[2] == "pt" and len(t) >= 10:
                out["pt"].append((int(t[3]), float(t[5]), float(t[7]),
                                  float(t[9])))
            elif len(t) > 3 and t[2] == "u":
                d = {"u": float(t[3])}
                i = 4
                while i < len(t) - 1:
                    d[t[i]] = float(t[i + 1])
                    i += 2
                out["u"] = d
    return out


def derive(q, scale, U, power, t_in=PVT_T, tw=TW):
    """The kernel's pvt profile + steadyThermalAdvance with wall + power."""
    area = 0.25 * math.pi * D * D * scale
    mass = PVT_RHO * q
    ds = L / NSEG
    p = 1.0e7
    t = t_in
    pts = [(1.0e7, t)]
    for _ in range(NSEG):
        v = mass / (PVT_RHO * area)
        re = PVT_RHO * v * D / PVT_MU
        f = churchill(re, ROUGH / D)
        p -= (f * ds / D) * PVT_RHO * v * v / 2.0
        if U > 0.0 and mass > 0.0:
            t = tw + (t - tw) * math.exp(-U * ds / (mass * CP))
        if power > 0.0 and mass > 0.0:
            t += power * ds / (mass * CP)
        pts.append((p, t))
    return pts, mass, area


def refuses(label, text, want):
    rr = run_text(text)
    out = (rr.stdout + rr.stderr).strip()
    check(f"refused: {label}", rr.returncode != 0 and want in out,
          out.splitlines()[-1][:140] if out else "no message")


# ---- 1. canonical case: stack U, thin-wall kappa, elastic fixed point ----
proc = run(CASE)
check("canonical wall case runs", proc.returncode == 0,
      (proc.stderr or proc.stdout)[-200:])
po = parse_output(proc.stdout)
U_want = 1.0 / (math.log((D / 2.0 + 0.01) / (D / 2.0))
                / (2.0 * math.pi * 45.0))
k_want = D / (2.1e11 * 0.01)
scale_want = 1.0 + k_want * 0.5 * (1.0e7 + 5.0e6)
w = po["wall"]
check("wallOut line is present with every honest field",
      all(k in w for k in ("elastic", "kappa", "areaScale", "U", "power",
                           "layers", "outerRadius")), f"{w}")
check("stack U = 1/(ln(r_out/r_in)/(2 pi k))",
      near(w.get("U", 0.0), U_want), f"{w.get('U')} vs {U_want}")
check("thermal summary carries the same U", po["u"] is not None
      and near(po["u"].get("u", 0.0), U_want), f"{po['u']}")
check("outerRadius = D/2 + sum(thickness)",
      near(w.get("outerRadius", 0.0), D / 2.0 + 0.01))
check("ELASTIC ON computes kappa = D/(E t)",
      near(w.get("kappa", 0.0), k_want, 1e-12), f"{w.get('kappa')} vs {k_want}")
check("areaScale = 1 + kappa * pMean",
      near(w.get("areaScale", 0.0), scale_want, 1e-12),
      f"{w.get('areaScale')} vs {scale_want}")
check("wallOut reports layers 1 and power 100",
      int(w.get("layers", -1)) == 1 and near(w.get("power", 0.0), 100.0))

# ---- 2. the printed profile re-derives with the elastic area ----
q = float(po["pipe"]["Q"])
scale = w["areaScale"]
pts, mass, area = derive(q, scale, U_want, 100.0)
check("hydraulics close the declared dp with the elastic A",
      near(pts[-1][0], 5.0e6, 1e-7), f"{pts[-1][0]}")
check("printed velocity equals q / A_eff",
      near(float(po["pipe"]["v"]), q / area, 1e-8),
      f"{po['pipe']['v']} vs {q / area}")
worst_p = max(abs(po["pt"][k][2] - pts[k][0]) for k in range(NSEG + 1))
worst_t = max(abs(po["pt"][k][3] - pts[k][1]) for k in range(NSEG + 1))
check("all 25 thermal pt pressures re-derive",
      worst_p <= 1e-6 * 1.0e7, f"worst {worst_p}")
check("all 25 thermal pt temperatures re-derive (wall then power)",
      worst_t <= 1e-6, f"worst {worst_t}")
check("power heats the outlet above the wall temperature",
      float(po["pipe"]["T"]) > TW
      and near(float(po["pipe"]["T"]), pts[-1][1], 1e-7))

# ---- 3. ELASTIC OFF leaves the hydraulics identical to the explicit U ----
stack_off = (f" heatCapacity {CP}; wallTemperature {TW};"
             f" wall {{ thickness (0.01); material (steel); }}")
exp_u = (f" heatCapacity {CP}; wallTemperature {TW}; wallHeatTransfer {U_want};")
p_off = run_text(pvt_case(stack_off, MATS))
p_exp = run_text(pvt_case(exp_u, MATS))
o_off = parse_output(p_off.stdout)
o_exp = parse_output(p_exp.stdout)
check("ELASTIC OFF twin wallOut areaScale is exactly 1",
      o_off["wall"].get("elastic") == "OFF"
      and o_off["wall"].get("areaScale") == 1.0)
pipe_same = (p_off.returncode == 0 and p_exp.returncode == 0
             and [l for l in p_off.stdout.splitlines() if " pipe P " in l]
             == [l for l in p_exp.stdout.splitlines() if " pipe P " in l])
check("ELASTIC OFF: pipe line byte-identical to explicit wallHeatTransfer",
      pipe_same)
check("stack U reproduces the explicit wallHeatTransfer temperature profile",
      len(o_off["pt"]) == len(o_exp["pt"]) == NSEG + 1
      and all(abs(o_off["pt"][k][3] - o_exp["pt"][k][3]) <= 1e-8
              for k in range(NSEG + 1)))
p_on = po
check("ELASTIC ON changes the rate (area grows) while velocity stays fixed",
      float(p_on["pipe"]["Q"]) > float(o_off["pipe"]["Q"])
      and near(float(p_on["pipe"]["v"]), float(o_off["pipe"]["v"]), 1e-9))

# ---- 4. multi-layer stack + explicit KAPPA override ----
mats2 = ("materials { steel { conductivity 45.0; emod 2.1e11; }"
         " foam { conductivity 0.03; emod 1.0e7; } }")
decl2 = (f" heatCapacity {CP}; wallTemperature {TW}; wall {{"
         " thickness (0.005 0.02); material (steel foam);"
         " elastic ON; kappa 1.0e-10; power 50.0; }")
p2 = run_text(pvt_case(decl2, mats2))
o2 = parse_output(p2.stdout)
r1, r2, r3 = D / 2.0, D / 2.0 + 0.005, D / 2.0 + 0.025
U2 = 1.0 / (math.log(r2 / r1) / (2.0 * math.pi * 45.0)
            + math.log(r3 / r2) / (2.0 * math.pi * 0.03))
check("two-layer stack runs and reports layers 2",
      p2.returncode == 0 and int(o2["wall"].get("layers", -1)) == 2,
      (p2.stderr or p2.stdout)[-160:])
check("two-layer U = series of both shells",
      near(o2["wall"].get("U", 0.0), U2), f"{o2['wall'].get('U')} vs {U2}")
check("two-layer outerRadius = D/2 + t1 + t2",
      near(o2["wall"].get("outerRadius", 0.0), r3))
check("explicit KAPPA overrides the thin-wall estimate",
      near(o2["wall"].get("kappa", 0.0), 1.0e-10, 1e-12)
      and near(o2["wall"].get("areaScale", 0.0), 1.0 + 1.0e-10 * 7.5e6, 1e-12))
pts2, _, _ = derive(float(o2["pipe"]["Q"]), o2["wall"]["areaScale"], U2, 50.0)
worst_t2 = max(abs(o2["pt"][k][3] - pts2[k][1]) for k in range(NSEG + 1))
check("two-layer + KAPPA temperature profile re-derives",
      worst_t2 <= 1e-6, f"worst {worst_t2}")

# ---- 5. POWER is a distributed source; POWER 0 / no power cools to wall ----
p_np = run_text(pvt_case(f" heatCapacity {CP}; wallTemperature {TW};"
                         " wall { thickness (0.01); material (steel); }", MATS))
o_np = parse_output(p_np.stdout)
pts_np, mass_np, _ = derive(float(o_np["pipe"]["Q"]), 1.0, U_want, 0.0)
check("no power: the stream relaxes to the wall temperature",
      o_np["wall"]["power"] == 0.0
      and near(float(o_np["pipe"]["T"]), pts_np[-1][1], 1e-8)
      and abs(float(o_np["pipe"]["T"]) - TW) < 1e-3)
check("power 100 heats the outlet relative to the unpowered twin",
      float(po["pipe"]["T"]) > float(o_np["pipe"]["T"]))
power_only = (f" heatCapacity {CP}; wall {{ power 500.0; }}")
p_po = run_text(pvt_case(power_only))
o_po = parse_output(p_po.stdout)
check("POWER-only wall needs no wallTemperature and runs",
      p_po.returncode == 0 and "wallOut" in p_po.stdout,
      (p_po.stderr or p_po.stdout)[-160:])
if p_po.returncode == 0:
    q_po = float(o_po["pipe"]["Q"])
    mass_po = PVT_RHO * q_po
    want_po = PVT_T + 500.0 * L / (mass_po * CP)
    check("POWER-only outlet = T_in + P L / (m c_p)",
          near(float(o_po["pipe"]["T"]), want_po, 1e-7),
          f"{o_po['pipe']['T']} vs {want_po}")

# ---- 6. no wall{} -> no wallOut line, no thermal T token ----
p_plain = run_text(pvt_case(""))
check("a wall-free case prints no wallOut line",
      p_plain.returncode == 0 and "wallOut" not in p_plain.stdout)

# ---- 7. loud refusals ----
def wdecl(inner, extra="", mats=MATS):
    return pvt_case(f" heatCapacity {CP}; wallTemperature {TW};"
                    f" wall {{ {inner} }}{extra}", mats)

refuses("wall unknown key",
        wdecl("thickness (0.01); material (steel); foo 1;"),
        "unknown key 'foo'")
refuses("thickness without material",
        wdecl("thickness (0.01);"), "needs both thickness and material")
refuses("material without thickness",
        wdecl("material (steel);"), "needs both thickness and material")
refuses("layer count mismatch",
        wdecl("thickness (0.01); material (steel steel);"),
        "one material per thickness entry")
refuses("non-positive thickness",
        wdecl("thickness (0); material (steel);"),
        "thickness must be positive")
refuses("undeclared material name",
        wdecl("thickness (0.01); material (mystery);"),
        "material 'mystery' is not declared in materials{}")
refuses("material without conductivity",
        wdecl("thickness (0.01); material (steel);",
              mats="materials { steel { emod 2.1e11; } }"),
        "needs a positive conductivity")
refuses("material unknown key",
        wdecl("thickness (0.01); material (steel);",
              mats="materials { steel { conductivity 45; density 7800; } }"),
        "unknown key 'density'")
refuses("material negative emod",
        wdecl("thickness (0.01); material (steel);",
              mats="materials { steel { conductivity 45; emod -1; } }"),
        "emod must be non-negative")
refuses("wall{} + insulation{} refused",
        pvt_case(f" heatCapacity {CP}; wallTemperature {TW};"
                 " insulation { innerRadius 0.05; thickness (0.01);"
                 " conductivity (0.05); }"
                 " wall { thickness (0.01); material (steel); }", MATS),
        "both insulation{} and wall{}")
refuses("wall{} + wallHeatTransfer refused",
        wdecl("thickness (0.01); material (steel);",
              extra=" wallHeatTransfer 10;"), "both wall{} and a wallHeatTransfer")
refuses("wall{} on a rectangular duct refused",
        pvt_case(f" heatCapacity {CP}; wallTemperature {TW}; ductHeight 0.05;"
                 " wall { thickness (0.01); material (steel); }", MATS),
        "non-circular bore")
refuses("kappa without elastic ON",
        wdecl("thickness (0.01); material (steel); kappa 1e-10;"),
        "kappa without elastic ON")
refuses("multi-layer elastic without kappa",
        wdecl("thickness (0.005 0.02); material (steel steel); elastic ON;"),
        "needs an explicit kappa")
refuses("elastic ON single layer without emod",
        wdecl("thickness (0.01); material (steel); elastic ON;",
              mats="materials { steel { conductivity 45; } }"),
        "needs a positive emod")
refuses("elastic invalid word",
        wdecl("thickness (0.01); material (steel); elastic MAYBE;"),
        "must be ON or OFF")
refuses("non-positive power",
        wdecl("power 0;"), "power must be positive")
refuses("negative power",
        wdecl("power -10;"), "power must be positive")
refuses("POWERCONTROL ON is a recorded boundary",
        wdecl("power 100; powerControl ON;"), "documented boundary")
refuses("power without heatCapacity",
        pvt_case(f" wallTemperature {TW};"
                 " wall { power 100; }", MATS),
        "without a positive heatCapacity")
refuses("empty wall{} refused",
        wdecl(""), "declares an empty wall{}")
refuses("layered wall without wallTemperature",
        pvt_case(f" heatCapacity {CP};"
                 " wall { thickness (0.01); material (steel); }", MATS),
        "needs wallTemperature")

# ---- 8. the transient row refuses a pipe-level wall{} ----
tcase = """
fluid { rho 850; mu 0.1; }
nodes { A { fixedPressure 5.0e5; } B { fixedPressure 0.0; } }
pipes { P { from A; to B; length 1000; diameter 0.02; roughness 0;
            elevation 0; wall { power 10; } } }
time { dt 0.05; endTime 0.1; }
"""
rr = run_text(tcase, exe=TRANSIENT)
out = (rr.stdout + rr.stderr).strip()
check("refused: the transient row refuses a pipe-level wall{}",
      rr.returncode != 0 and "declares a thermal parameter" in out,
      out.splitlines()[-1][:140] if out else "no message")

bad = [(n, note) for n, ok, note in checks if not ok]
for n, ok, note in checks:
    if not ok:
        print("FAIL", n, note)
print(f"wall: {sum(1 for _, ok, _ in checks if ok)}/{len(checks)} checks passed")
if bad:
    sys.exit(1)
