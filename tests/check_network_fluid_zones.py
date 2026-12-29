#!/usr/bin/env python3
"""Verification of static multi-fluid PVT zones across separate PVT files
(5.525 PVTZONE).

usage: check_network_fluid_zones.py <exe> <case.dict>

A steady pvt network historically prices every row with ONE rho(p)/mu(p) table
(the case's `fluid pvt ...`). The opt-in `fluidZones{}` block lets several
separate PVT files coexist in one network: each zone names a `file` carrying
its own `fluid { pvt { ... } }` block (tabulated rho/mu lists or a generated
PR76 + LBC compositional table) and the `pipes` priced with it. Unzoned rows
keep the case's own fluid bit for bit; the zones are static fluid partitions,
so a node joining two zones conserves the volumetric rate each row delivers at
the shared node pressure (no composition mixing across a zone boundary is
claimed here - that is compositionTracking's job within one component set).

This checker does not trust any kernel property function. It:
  tables   independently re-derives the PR76 (lowest-Gibbs) phase density and
           LBC residual viscosity for the base fluid and the light zone file,
           and copies the Dense zone's declared rho/mu list, then holds every
           `pvtTable` / `fluidZoneTable` row against that rebuild (1e-9);
  zones    checks the partition summary (zones 2, pipes 2, names Light Dense),
           that the unzoned R1 has no fluidZone row, and that R2/R3 carry their
           zone names and report rho/mu interpolated from THEIR OWN table at
           both endpoint pressures (1e-9), and their Q equal the pipe-line Q;
  flow     checks the zone-boundary node J: Q_R1 = Q_R2 + Q_R3 (volumetric
           conservation), p_G - p_J = dp_R1 and p_J - p_E = dp_R2 = dp_R3, the
           held pressures, and that the multi-zone solve actually moves the
           state relative to the single-fluid twin (p_J, R2/R3 Q);
  twin     runs the same deck without `fluidZones{}`: no fluidZone token is
           printed at all; and a zone whose file repeats the base fluid
           reproduces the unzoned node/pipe/steady lines byte for byte;
  refuse   malformed declarations fail loudly: empty block, unknown zone key,
           missing file/pipes, empty pipe list, unknown pipe, duplicate pipe,
           unreadable/missing file, fluid-less file, constant-fluid file,
           black-oil file, non-compositional zone file under compositionTracking.
           A zone file that declares `liveFlash true` is accepted since 5.557
           (PVTZONELF) and is verified by check_network_fluid_zone_live_flash.py.
  combo    (5.699 PVTZONECOMP) fluidZones and compositionTracking compose: two
           feeds mix at J by molar flow, R1/R2 carry their Dirichlet feeds,
           R3/R4 carry the mixed J composition and are repriced on Light/Dense
           zone pressure grids (4 vs 5 rows), with every compositionTable row
           rebuilt independently from PR76 + LBC at the printed row mole.
"""
import math
import os
import re
import subprocess
import sys
import tempfile

if len(sys.argv) != 3:
    raise SystemExit(__doc__)

exe, case = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2])
case_dir = os.path.dirname(os.path.abspath(case))
TMP = tempfile.mkdtemp(prefix="chflow-pvtz-")

# ---------------------------------------------------------------------------
# Independent PR76 + LBC (same published defining equations as the repository's
# compositional table path; constants from the built-in component table).
# ---------------------------------------------------------------------------
R = 8.314462618
SQRT2 = 1.4142135623730951
OMEGA_A = 0.45723552892138218
OMEGA_B = 0.07779607390388846
ATM = 101325.0
ZC = 0.3074
CT = {
    "methane": (16.043, 190.564, 45.992e5, 0.0115),
    "ethane": (30.070, 305.322, 48.722e5, 0.0995),
    "propane": (44.097, 369.834, 42.477e5, 0.1523),
}
NAMES = ["methane", "ethane", "propane"]
GRID = [1.0e6, 3.0e6, 5.0e6, 8.0e6]
T_CASE = 300.0
BASE_Z = [0.70, 0.20, 0.10]
LIGHT_Z = [0.90, 0.07, 0.03]
DENSE_TABLE = [(18.0, 8.0e-6), (54.0, 1.1e-5), (90.0, 1.4e-5), (144.0, 1.9e-5)]
P_G = 5.0e6
P_E = 3.0e6


def pr76_kappa(w):
    return 0.37464 + 1.54226 * w - 0.26992 * w * w


def cbrt(x):
    return math.copysign(abs(x) ** (1.0 / 3.0), x)


def cubic_roots(c2, c1, c0):
    p = c1 - c2 * c2 / 3.0
    q = 2.0 * c2 * c2 * c2 / 27.0 - c2 * c1 / 3.0 + c0
    disc = q * q / 4.0 + p * p * p / 27.0
    shift = -c2 / 3.0
    if disc > 0.0:
        s = math.sqrt(disc)
        return [cbrt(-q / 2.0 + s) + cbrt(-q / 2.0 - s) + shift]
    if p >= 0.0:
        return [shift]
    r = math.sqrt(-p * p * p / 27.0)
    m = 2.0 * math.sqrt(-p / 3.0)
    theta = math.acos(max(-1.0, min(1.0, -q / (2.0 * r))))
    return sorted(m * math.cos((theta + 2.0 * k * math.pi) / 3.0) + shift
                  for k in range(3))


def pr_state(zs, T, p):
    n = len(NAMES)
    MW = [CT[c][0] * 1.0e-3 for c in NAMES]
    M = sum(z * m for z, m in zip(zs, MW))
    RT = R * T
    aI, bI = [], []
    for c in NAMES:
        _, Tc, Pc, w = CT[c]
        alpha = (1.0 + pr76_kappa(w) * (1.0 - math.sqrt(T / Tc))) ** 2
        Rtc = R * Tc
        aI.append(OMEGA_A * Rtc * Rtc / Pc * alpha)
        bI.append(OMEGA_B * Rtc / Pc)
    bMix = sum(zs[i] * bI[i] for i in range(n))
    aMix = sum(zs[i] * zs[j] * math.sqrt(aI[i] * aI[j])
               for i in range(n) for j in range(n))
    A = aMix * p / (RT * RT)
    B = bMix * p / RT
    roots = [z for z in cubic_roots(-(1.0 - B), A - 3.0 * B * B - 2.0 * B,
                                     -(A * B - B * B - B ** 3))
             if z > B * (1.0 + 1e-12)]
    distinct = sorted(set(roots))
    if not distinct:
        raise SystemExit("PR cubic has no physical root")

    def lnphi(Z):
        logTerm = math.log((Z + (1.0 + SQRT2) * B) / (Z + (1.0 - SQRT2) * B))
        out = []
        for i in range(n):
            sumA = sum(zs[j] * math.sqrt(aI[i] * aI[j]) for j in range(n))
            biB = bI[i] / bMix
            out.append(biB * (Z - 1.0) - math.log(Z - B)
                       - A / (2.0 * SQRT2 * B) * (2.0 * sumA / aMix - biB) * logTerm)
        return out

    Z = min(distinct, key=lambda z: sum(zs[i] * lnphi(z)[i] for i in range(n)))
    return Z, Z * RT / p, M


def xi(Tc, Pc, MW):
    return Tc ** (1.0 / 6.0) / (math.sqrt(MW) * (Pc / ATM) ** (2.0 / 3.0))


def stiel_thodos(T, Tc, Pc, MW):
    Tr = T / Tc
    x = xi(Tc, Pc, MW)
    cp = (17.78e-5 * (4.58 * Tr - 1.67) ** 0.625 / x if Tr > 1.5
          else 34.0e-5 * Tr ** 0.94 / x)
    return cp * 1.0e-3


def lbc(T, Vm, zs):
    MWs = [CT[c][0] for c in NAMES]
    Tcs = [CT[c][1] for c in NAMES]
    Pcs = [CT[c][2] for c in NAMES]
    Vcs = [ZC * R * t / pc for t, pc in zip(Tcs, Pcs)]
    Tc = sum(z * t for z, t in zip(zs, Tcs))
    MW = sum(z * m for z, m in zip(zs, MWs))
    Pc = sum(z * p for z, p in zip(zs, Pcs))
    Vc = sum(z * v for z, v in zip(zs, Vcs))
    rr = Vc / Vm
    num = sum(z * stiel_thodos(T, t, p, m) * math.sqrt(m)
              for z, t, p, m in zip(zs, Tcs, Pcs, MWs))
    den = sum(z * math.sqrt(m) for z, m in zip(zs, MWs))
    mu0_cp = num / den * 1.0e3
    poly = (0.1023 + 0.023364 * rr + 0.058533 * rr ** 2
            - 0.040758 * rr ** 3 + 0.0093324 * rr ** 4)
    return (mu0_cp + (poly ** 4 - 1.0e-4) / xi(Tc, Pc, MW)) * 1.0e-3


def fluid_table(z, T):
    z = [v / sum(z) for v in z]
    out = []
    for p in GRID:
        _, Vm, M = pr_state(z, T, p)
        out.append((M / Vm, lbc(T, Vm, z)))
    return out


def interp(vals, p, grid=GRID):
    if p <= grid[0]:
        return vals[0]
    if p >= grid[-1]:
        return vals[-1]
    for i in range(len(grid) - 1):
        if grid[i] <= p <= grid[i + 1]:
            t = (p - grid[i]) / (grid[i + 1] - grid[i])
            return vals[i] + (vals[i + 1] - vals[i]) * t
    return vals[-1]


fails = []
nchecks = [0]


def check(name, ok, detail=""):
    nchecks[0] += 1
    if not ok:
        fails.append(name + (f"  [{detail}]" if detail else ""))


def close(name, got, want, rtol, atol=0.0):
    ok = abs(got - want) <= atol + rtol * abs(want)
    check(name, ok, f"got {got:.12g} want {want:.12g}")


def close_vec(name, got, want, rtol, atol=1e-12):
    worst = max(abs(a - b) for a, b in zip(got, want))
    scale = max(abs(b) for b in want)
    check(name, worst <= atol + rtol * scale,
          f"got {['%.12g' % v for v in got]} want {['%.12g' % v for v in want]}")


PREFIX = "[chflow] "


def text_lines(out):
    return [l[len(PREFIX):] if l.startswith(PREFIX) else l
            for l in out.splitlines() if l.strip()]


def run(path, cwd=None):
    p = subprocess.run([exe, path], capture_output=True, text=True, cwd=cwd)
    return p.returncode, p.stdout + p.stderr


def parse(lines):
    d = {"nodes": {}, "pipes": {}, "base": [], "ztab": {}, "zrows": {},
         "summary": None, "steady": None}
    for l in lines:
        m = re.match(r"pvtTable p (\S+) rho (\S+) mu (\S+)$", l)
        if m:
            d["base"].append(tuple(float(m.group(k)) for k in (1, 2, 3)))
            continue
        m = re.match(r"fluidZoneTable (\S+) p (\S+) rho (\S+) mu (\S+)$", l)
        if m:
            d["ztab"].setdefault(m.group(1), []).append(
                tuple(float(m.group(k)) for k in (2, 3, 4)))
            continue
        m = re.match(r"fluidZoneSummary zones (\d+) pipes (\d+) names ?(.*)$", l)
        if m:
            d["summary"] = (int(m.group(1)), int(m.group(2)),
                            m.group(3).split())
            continue
        m = re.match(r"fluidZone (\S+) zone (\S+) q (\S+) pFrom (\S+) rhoFrom (\S+) "
                     r"muFrom (\S+) pTo (\S+) rhoTo (\S+) muTo (\S+)$", l)
        if m:
            d["zrows"][m.group(1)] = {
                "zone": m.group(2), "q": float(m.group(3)),
                "pFrom": float(m.group(4)), "rhoFrom": float(m.group(5)),
                "muFrom": float(m.group(6)), "pTo": float(m.group(7)),
                "rhoTo": float(m.group(8)), "muTo": float(m.group(9))}
            continue
        m = re.match(r"node (\S+) p (\S+)$", l)
        if m:
            d["nodes"][m.group(1)] = float(m.group(2))
            continue
        m = re.match(r"pipe (\S+) Q (\S+) v (\S+) Re (\S+) f (\S+) dp (\S+)$", l)
        if m:
            d["pipes"][m.group(1)] = {"Q": float(m.group(2)),
                                      "v": float(m.group(3)),
                                      "Re": float(m.group(4)),
                                      "f": float(m.group(5)),
                                      "dp": float(m.group(6)), "line": m.group(0)}
            continue
        m = re.match(r"steady solved: iterations=(\d+) residual=(\S+) \((.*)\)$", l)
        if m:
            d["steady"] = {"iterations": int(m.group(1)),
                           "residual": float(m.group(2)),
                           "status": m.group(3)}
    return d


# ---------------------------------------------------------------------------
# 1. the declared multi-zone case
# ---------------------------------------------------------------------------
src = open(case).read()
rc, out = run(case, cwd=case_dir)
check("multi-zone case returns 0", rc == 0, out[-300:])
L = text_lines(out)
d = parse(L)

check("base pvtTable echoed", len(d["base"]) == len(GRID),
      f"rows={len(d['base'])}")
check("summary parsed", d["summary"] is not None)
if d["summary"]:
    check("summary: 2 zones, 2 zoned pipes, names Light Dense",
          d["summary"] == (2, 2, ["Light", "Dense"]), str(d["summary"]))
check("both zone tables echoed", set(d["ztab"]) == {"Light", "Dense"},
      str(sorted(d["ztab"])))
check("ezone rows exist for exactly the two zoned pipes",
      set(d["zrows"]) == {"R2", "R3"}, str(sorted(d["zrows"])))
check("unzoned R1 has no fluidZone row", "R1" not in d["zrows"])
check("node lines parsed", set(d["nodes"]) == {"G", "J", "E"},
      str(sorted(d["nodes"])))
check("pipe lines parsed", set(d["pipes"]) == {"R1", "R2", "R3"},
      str(sorted(d["pipes"])))
check("steady solve converged", d["steady"] is not None
      and d["steady"]["status"] == "converged" and d["steady"]["residual"] < 1e-9)
for l in L:
    if l.startswith("fluidZone R1 "):
        check("R1 has no fluidZone row (loose search)", False, l)

# 2. independent tables
base_tab = fluid_table(BASE_Z, T_CASE)
light_tab = fluid_table(LIGHT_Z, T_CASE)
for i, (p, rho, mu) in enumerate(d["base"]):
    close(f"base p[{i}]", p, GRID[i], 1e-12)
    close(f"base rho[{i}] independent PR", rho, base_tab[i][0], 1e-9)
    close(f"base mu[{i}] independent LBC", mu, base_tab[i][1], 1e-9)
for i, (p, rho, mu) in enumerate(d["ztab"].get("Light", [])):
    close(f"Light table p[{i}]", p, GRID[i], 1e-12)
    close(f"Light table rho[{i}] independent PR", rho, light_tab[i][0], 1e-9)
    close(f"Light table mu[{i}] independent LBC", mu, light_tab[i][1], 1e-9)
for i, (p, rho, mu) in enumerate(d["ztab"].get("Dense", [])):
    close(f"Dense table p[{i}]", p, GRID[i], 1e-12)
    close(f"Dense table rho[{i}] copied from file", rho, DENSE_TABLE[i][0], 1e-12)
    close(f"Dense table mu[{i}] copied from file", mu, DENSE_TABLE[i][1], 1e-12)

# 3. per-pipe zone fluid states interpolated from the pipe's OWN table
zmap = {"R2": ("Light", light_tab), "R3": ("Dense", DENSE_TABLE)}
for pn, (zname, tab) in zmap.items():
    row = d["zrows"].get(pn)
    check(f"{pn} row parsed", row is not None)
    if not row:
        continue
    check(f"{pn} carries zone {zname}", row["zone"] == zname, row["zone"])
    close(f"{pn} q equals pipe Q", row["q"], d["pipes"][pn]["Q"], 1e-9)
    close(f"{pn} pFrom equals shared node pressure",
          row["pFrom"], d["nodes"]["J"], 1e-9)
    close(f"{pn} pTo equals node E pressure", row["pTo"], P_E, 1e-9)
    r_vals = [t[0] for t in tab]
    m_vals = [t[1] for t in tab]
    close(f"{pn} rhoFrom from its zone table",
          row["rhoFrom"], interp(r_vals, row["pFrom"]), 1e-9)
    close(f"{pn} muFrom from its zone table",
          row["muFrom"], interp(m_vals, row["pFrom"]), 1e-9)
    close(f"{pn} rhoTo from its zone table",
          row["rhoTo"], interp(r_vals, row["pTo"]), 1e-9)
    close(f"{pn} muTo from its zone table",
          row["muTo"], interp(m_vals, row["pTo"]), 1e-9)

# 4. zone-boundary conservation and pressure relations
q1, q2, q3 = (d["pipes"][k]["Q"] for k in ("R1", "R2", "R3"))
check("all three rows flow G/J -> E (positive Q)", q1 > 0 and q2 > 0 and q3 > 0,
      f"{q1} {q2} {q3}")
close("node J conserves volumetric rate: Q_R1 = Q_R2 + Q_R3",
      q1, q2 + q3, 1e-9)
close("held node G pressure", d["nodes"]["G"], P_G, 1e-12)
check("node E held at 3 MPa", abs(d["nodes"]["E"] - P_E) < 1.0)
close("p_G - p_J equals R1 dp", P_G - d["nodes"]["J"], d["pipes"]["R1"]["dp"], 1e-8)
close("p_J - p_E equals R2 dp", d["nodes"]["J"] - P_E,
      d["pipes"]["R2"]["dp"], 1e-8)
close("p_J - p_E equals R3 dp", d["nodes"]["J"] - P_E,
      d["pipes"]["R3"]["dp"], 1e-8)
check("zone boundary pressure rises above the sink",
      d["nodes"]["J"] > P_E and d["nodes"]["J"] < P_G, str(d["nodes"]["J"]))

# each zone's density at pJ must be the interpolation of its own table and
# differ from the base fluid's density there
rho_base_J = interp([t[0] for t in base_tab], d["nodes"]["J"])
check("zone Light and Dense densities differ from the base fluid at pJ",
      abs(d["zrows"]["R2"]["rhoFrom"] / rho_base_J - 1.0) > 0.05
      and abs(d["zrows"]["R3"]["rhoFrom"] / rho_base_J - 1.0) > 0.05,
      f"base={rho_base_J}")

# 5. no-block twin, identical-fluid zone identity
zblock = re.search(r"fluidZones\s*\{.*?\n\}\n", src, re.S)
check("case declares fluidZones block", zblock is not None)
twin_txt = src.replace(zblock.group(0), "")
twin_path = os.path.join(TMP, "twin.dict")
open(twin_path, "w").write(twin_txt)
rct, outt = run(twin_path)
check("unzoned twin returns 0", rct == 0, outt[-200:])
check("unzoned twin prints no fluidZone token at all",
      "fluidZone" not in outt)
dt = parse(text_lines(outt))
check("unzoned twin still has base pvtTable and 3 pipes",
      len(dt["base"]) == len(GRID) and set(dt["pipes"]) == {"R1", "R2", "R3"})
check("zones move the hydraulic state relative to the single-fluid twin "
      f"(pJ {dt['nodes']['J']:.6g} -> {d['nodes']['J']:.6g})",
      abs(d["nodes"]["J"] - dt["nodes"]["J"]) > 1.0
      and abs(d["pipes"]["R2"]["Q"] / dt["pipes"]["R2"]["Q"] - 1.0) > 0.01)

# zone file repeating the base fluid must reproduce the unzoned solve exactly
mfluid = re.search(r"fluid\s*\{.*?\n\}\n", src, re.S)
base_zone = os.path.join(TMP, "basezone.dict")
open(base_zone, "w").write(mfluid.group(0))
same_txt = src.replace(zblock.group(0),
                       "fluidZones\n{\n    Base\n    {\n        file \"%s\";\n"
                       "        pipes ( R1 R2 R3 );\n    }\n}\n" % base_zone)
same_path = os.path.join(TMP, "same.dict")
open(same_path, "w").write(same_txt)
rcs, outs = run(same_path)
check("identical-fluid zone case returns 0", rcs == 0, outs[-200:])
ks = [l for l in text_lines(outs)
      if re.match(r"(node |pipe |steady )", l)]
kt = [l for l in text_lines(outt)
      if re.match(r"(node |pipe |steady )", l)]
check("a zone repeating the base fluid reproduces the unzoned node/pipe/"
      "steady lines byte for byte", ks == kt,
      "; ".join(a + " != " + b for a, b in zip(ks, kt) if a != b)[:200])
check("identical-fluid zone still announces its summary and table",
      any(l.startswith("fluidZoneSummary zones 1 pipes 3") for l in
          text_lines(outs)) and "fluidZoneTable Base p" in outs)

# ---------------------------------------------------------------------------
# 5.5b. 5.699 (PVTZONECOMP): fluidZones x compositionTracking
# ---------------------------------------------------------------------------
combo_zoneA = os.path.join(TMP, "combo_zoneA.dict")
combo_zoneB = os.path.join(TMP, "combo_zoneB.dict")
open(combo_zoneA, "w").write(
    "fluid\n{\n    pvt\n    {\n"
    "        pressure ( 1.0e6 3.0e6 5.0e6 8.0e6 );\n"
    "        compositional\n        {\n"
    "            composition { methane 0.90; ethane 0.07; propane 0.03; }\n"
    "            temperature 300.0;\n            phase stable;\n"
    "        }\n    }\n}\n")
open(combo_zoneB, "w").write(
    "fluid\n{\n    pvt\n    {\n"
    "        pressure ( 1.0e6 2.5e6 5.0e6 8.0e6 10.0e6 );\n"
    "        compositional\n        {\n"
    "            composition { methane 0.50; ethane 0.30; propane 0.20; }\n"
    "            temperature 300.0;\n            phase stable;\n"
    "        }\n    }\n}\n")
combo_deck = r"""fluid
{
    pvt
    {
        pressure ( 1.0e6 3.0e6 5.0e6 8.0e6 );
        compositional
        {
            composition { methane 0.70; ethane 0.20; propane 0.10; }
            temperature 300.0;
            phase stable;
        }
    }
}
nodes
{
    G1 { pressure 5.0e6; composition { methane 0.90; ethane 0.07; propane 0.03; } }
    G2 { pressure 5.0e6; composition { methane 0.20; ethane 0.50; propane 0.30; } }
    J  { }
    E  { pressure 3.0e6; }
}
pipes
{
    R1 { from G1; to J; length 1000; diameter 0.100; roughness 4.6e-5; }
    R2 { from G2; to J; length 1000; diameter 0.100; roughness 4.6e-5; }
    R3 { from J; to E; length 800; diameter 0.100; roughness 4.6e-5; }
    R4 { from J; to E; length 1200; diameter 0.120; roughness 4.6e-5; }
}
sources
{
    S1 { node G1; rate 0.020; }
    S2 { node G2; rate 0.010; }
}
fluidZones
{
    Light { file "combo_zoneA.dict"; pipes ( R3 ); }
    Dense { file "combo_zoneB.dict"; pipes ( R4 ); }
}
compositionTracking { maxPasses 40; tolerance 1e-10; underRelaxation 0.8; }
solve { maxIter 300; tol 1e-11; }
"""
combo_path = os.path.join(TMP, "combo.dict")
open(combo_path, "w").write(combo_deck)
rcc, outc = run(combo_path, cwd=TMP)
Lc = text_lines(outc)
check("combo: fluidZones + compositionTracking returns 0 and converges",
      rcc == 0 and any(l.startswith("compositionTracking passes")
                       and "converged yes" in l and "repriced yes" in l
                       for l in Lc), outc[-300:])
comp_rows = {}
comp_nodes = {}
comp_tabs = {}
for l in Lc:
    m = re.match(r"compositionRow (\S+) up (\S+) q (\S+) rhoIn (\S+) M (\S+) "
                 r"nDot (\S+) pvt (\S+) mole (.*)$", l)
    if m:
        comp_rows[m.group(1)] = {
            "up": m.group(2), "q": float(m.group(3)),
            "rhoIn": float(m.group(4)), "M": float(m.group(5)),
            "nDot": float(m.group(6)), "route": m.group(7),
            "mole": [float(x) for x in m.group(8).split()]}
        continue
    m = re.match(r"compositionNode (\S+) feed (\S+) mole (.*)$", l)
    if m:
        comp_nodes[m.group(1)] = {
            "feed": m.group(2), "mole": [float(x) for x in m.group(3).split()]}
        continue
    m = re.match(r"compositionTable (\S+) p (\S+) rho (\S+) mu (\S+)$", l)
    if m:
        comp_tabs.setdefault(m.group(1), []).append(
            (float(m.group(2)), float(m.group(3)), float(m.group(4))))
check("combo: four compositionRow and four compositionNode lines",
      set(comp_rows) == {"R1", "R2", "R3", "R4"} and set(comp_nodes) ==
      {"G1", "G2", "J", "E"}, str(sorted(comp_rows)) + str(sorted(comp_nodes)))
check("combo: R1/R2 read their Dirichlet feeds, R3/R4 read J",
      comp_rows.get("R1", {}).get("up") == "G1"
      and comp_rows.get("R2", {}).get("up") == "G2"
      and comp_rows.get("R3", {}).get("up") == "J"
      and comp_rows.get("R4", {}).get("up") == "J",
      str({k: v.get("up") for k, v in comp_rows.items()}))
if len(comp_rows) == 4:
    close_vec("combo: R1 carries G1 feed",
              comp_rows["R1"]["mole"], [0.90, 0.07, 0.03], 1e-9)
    close_vec("combo: R2 carries G2 feed",
              comp_rows["R2"]["mole"], [0.20, 0.50, 0.30], 1e-9)
    n1, n2 = comp_rows["R1"]["nDot"], comp_rows["R2"]["nDot"]
    mixJ = [(n1 * comp_rows["R1"]["mole"][i] + n2 * comp_rows["R2"]["mole"][i])
            / (n1 + n2) for i in range(3)]
    close_vec("combo: J is the molar-flow mean of R1 and R2",
              comp_nodes["J"]["mole"], mixJ, 1e-8)
    close_vec("combo: R3/R4 carry the mixed J composition",
              comp_rows["R3"]["mole"], mixJ, 1e-8)
    close_vec("combo: R3/R4 carry the mixed J composition (R4)",
              comp_rows["R4"]["mole"], mixJ, 1e-8)
    check("combo: mixed J differs from both feeds and the base fluid",
          abs(mixJ[0] - 0.70) > 0.02 and abs(mixJ[0] - 0.90) > 0.05
          and abs(mixJ[0] - 0.20) > 0.05, str(mixJ))
    check("combo: all four rows are repriced with own tables (zone route)",
          all(comp_rows[k]["route"] == "zone" for k in
              ("R1", "R2", "R3", "R4")),
          str({k: v["route"] for k, v in comp_rows.items()}))
    g3 = [p for p, _, _ in comp_tabs.get("R3", [])]
    g4 = [p for p, _, _ in comp_tabs.get("R4", [])]
    gr = [p for p, _, _ in comp_tabs.get("R1", [])]
    check("combo: Light zone reprices R3 on its 4-point grid",
          len(g3) == 4 and all(abs(a - b) < 1e-6 for a, b in
                               zip(g3, [1e6, 3e6, 5e6, 8e6])), str(g3))
    check("combo: Dense zone reprices R4 on its 5-point grid",
          len(g4) == 5 and all(abs(a - b) < 1e-6 for a, b in
                               zip(g4, [1e6, 2.5e6, 5e6, 8e6, 10e6])), str(g4))
    check("combo: unzoned R1 keeps the base 4-point grid",
          len(gr) == 4, str(gr))

    def table_grid(z, grid):
        out = []
        for p in grid:
            _, Vm, M = pr_state(z, T_CASE, p)
            out.append((M / Vm, lbc(T_CASE, Vm, z)))
        return out

    # R3/R4 are priced at the mixed J composition on their own zone grids.
    for row_name, grid in (("R3", [1e6, 3e6, 5e6, 8e6]),
                           ("R4", [1e6, 2.5e6, 5e6, 8e6, 10e6])):
        want = table_grid(comp_rows[row_name]["mole"], grid)
        got = comp_tabs.get(row_name, [])
        check(f"combo: {row_name} compositionTable has {len(grid)} rows",
              len(got) == len(grid), f"{len(got)}")
        for i, (p, rho, mu) in enumerate(got):
            if i >= len(want):
                break
            close(f"combo: {row_name} rho[{i}] independent PR at mixed J",
                  rho, want[i][0], 1e-8)
            close(f"combo: {row_name} mu[{i}] independent LBC at mixed J",
                  mu, want[i][1], 1e-8)

# twin without compositionTracking: pure fluidZones still runs, no composition
# rows/tables, and the tracked run moves its hydraulics.
ct_block = re.search(r"compositionTracking\s*\{.*?\}\n", combo_deck, re.S).group(0)
twin_combo_path = os.path.join(TMP, "combo_twin.dict")
# without compositionTracking the node composition datums must be removed too
# (the loader refuses a composition datum read by nothing).
twin_combo_deck = re.sub(r";\s*composition\s*\{.*?\}",
                         ";", combo_deck.replace(ct_block, ""))
open(twin_combo_path, "w").write(twin_combo_deck)
rctc, outtc = run(twin_combo_path, cwd=TMP)
check("combo: twin without compositionTracking returns 0 and prints no "
      "compositionRow/compositionTable",
      rctc == 0 and "compositionRow" not in outtc
      and "compositionTable" not in outtc, outtc[-200:])
dtc = parse(text_lines(outtc))
dc = parse(Lc)
check("combo: twin has parsed J pressure",
      "J" in dtc["nodes"] and "J" in dc["nodes"], outtc[-400:])
if "J" in dtc["nodes"] and "J" in dc["nodes"]:
    check("combo: compositionTracking moves the hydraulic state vs pure "
          "fluidZones twin",
          abs(dc["nodes"]["J"] - dtc["nodes"]["J"]) > 1.0
          or abs(dc["pipes"]["R3"]["Q"] / dtc["pipes"]["R3"]["Q"] - 1.0) > 1e-3,
          f"{dtc['nodes']['J']} -> {dc['nodes']['J']}")

# ---------------------------------------------------------------------------
# 6. loud refusals
# ---------------------------------------------------------------------------
abs_src = src.replace('"zoneA.dict"', '"%s"' % os.path.join(case_dir, "zoneA.dict"))
abs_src = abs_src.replace('"zoneB.dict"', '"%s"' % os.path.join(case_dir, "zoneB.dict"))
zb = re.search(r"fluidZones\s*\{.*?\n\}\n", abs_src, re.S).group(0)


def variant(tag, text):
    p = os.path.join(TMP, tag + ".dict")
    open(p, "w").write(text)
    return run(p)


def refuses(tag, text, needle):
    rc_, out_ = variant(tag, text)
    check(f"refused: {tag}", rc_ != 0 and needle in out_,
          (out_.splitlines()[-1] if out_ else "no output")[:200])


refuses("empty_zones",
        abs_src.replace(zb, "fluidZones\n{\n}\n"),
        "fluidZones declares no zone")
refuses("unknown_key",
        abs_src.replace("        file \"%s\";" % os.path.join(case_dir, "zoneA.dict"),
                        "        file \"%s\";\n        bogus 1;"
                        % os.path.join(case_dir, "zoneA.dict")),
        "unknown key 'bogus'")
refuses("missing_file",
        abs_src.replace("        file \"%s\";" % os.path.join(case_dir, "zoneA.dict"),
                        ""),
        "needs file")
refuses("missing_pipes",
        abs_src.replace("        pipes ( R2 );", ""),
        "needs pipes")
refuses("empty_pipes",
        abs_src.replace("        pipes ( R2 );", "        pipes ( );"),
        "lists no pipe")
refuses("unknown_pipe",
        abs_src.replace("        pipes ( R2 );", "        pipes ( R9 );"),
        "names unknown pipe 'R9'")
refuses("duplicate_pipe",
        abs_src.replace("        pipes ( R3 );", "        pipes ( R2 R3 );"),
        "is assigned to zones")
bad_file = os.path.join(TMP, "missing_zone.dict")
refuses("file_not_found",
        abs_src.replace(os.path.join(case_dir, "zoneA.dict"), bad_file),
        "fluidZones zone 'Light' file")
nofluid = os.path.join(TMP, "nofluid.dict")
open(nofluid, "w").write("nodes\n{\n    A { pressure 1e6; }\n}\n")
refuses("file_without_fluid",
        abs_src.replace(os.path.join(case_dir, "zoneA.dict"), nofluid),
        "zone file has no fluid block")
constzone = os.path.join(TMP, "const_zone.dict")
open(constzone, "w").write("fluid\n{\n    rho 800;\n    mu 1e-3;\n}\n")
refuses("constant_fluid_zone_file",
        abs_src.replace(os.path.join(case_dir, "zoneA.dict"), constzone),
        "must declare fluid pvt")
blackzone = os.path.join(TMP, "black_zone.dict")
open(blackzone, "w").write(
    "fluid\n{\n    blackoil\n    {\n        oilDensity 850;\n        gor 100;\n"
    "        waterCut 0.1;\n        temperature 300;\n    }\n}\n")
refuses("blackoil_zone_file",
        abs_src.replace(os.path.join(case_dir, "zoneA.dict"), blackzone),
        "must declare fluid pvt")
refuses("non_compositional_zone_with_tracking",
        abs_src + "\ncompositionTracking\n{\n    maxPasses 10;\n    tolerance 1e-12;\n}\n",
        "is not compositional")
refuses("non_pvt_base",
        re.sub(r"fluid\s*\{.*?\n\}\n", "fluid\n{\n    rho 800;\n    mu 1e-3;\n}\n",
               abs_src, count=1, flags=re.S),
        "fluidZones needs a fluid pvt network fluid")

print()
if fails:
    print(f"{len(fails)} PVTZONE judgment(s) FAILED (of {nchecks[0]}):")
    for f in fails:
        print("  -", f)
    sys.exit(1)
print(f"all {nchecks[0]} PVTZONE judgments passed")
