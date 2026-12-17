#!/usr/bin/env python3
"""Verification of network-level multicomponent composition tracking (5.507 NETCOMP).

usage: check_network_composition_tracking.py <exe> <case.dict>

The opt-in `compositionTracking{}` block lets each node declare its own feed
composition and carries every stream's mole-fraction vector along the solved
flow field: each pipe is priced with the EOS fluid regenerated at the
composition its upstream node leaves with (PR76 phase density + LBC residual
viscosity on the declared pressure grid), junctions mix by MOLAR flow rate
Ndot = |Q| rho(p_up) / M, and the flows are re-solved.

This checker does not trust the kernel's property or mixing functions. It:
  formula  re-derives PR76 (lowest-Gibbs root) phase density and LBC viscosity
           from first principles for the 3-component methane/ethane/propane
           mixture (independent Python transcription);
  base     holds every printed `pvtTable p rho mu` row of the base composition
           against the independent rebuild to 1e-9;
  zones    holds every `compositionTable <pipe> p rho mu` row of a repriced row
           against the independent rebuild at the composition printed on its
           `compositionRow` line, and requires the base rows to carry no zone
           table at all;
  rates    checks each row's upstream node matches the solved flow polarity,
           its molar mass M against sum(z_i MW_i), its entry density rhoIn
           against the independent table interpolated at the upstream node
           pressure, and its molar rate nDot against |Q| rhoIn / M;
  feeds    pins the Dirichlet feed rows (R1 == G1, R2 == G2 exactly);
  mixing   re-derives the junction J1 composition from the reported arriving
           rows plus the sources{} injection at J1 (base fluid, evaluated at
           the node pressure) by molar-flow conservation, and pins the two
           wrong readings a volumetric- or mass-flow-weighted mean would give;
  conserv  checks the volumetric junction balance Q_R3 = Q_R1 + Q_R2 + Q_inj;
  gate     runs the same network WITHOUT the block (twin): a tracked run that
           declares no distinct feed (block present, no node compositions) must
           be byte-identical to the twin on every non-`composition` line, and
           report repriced no / maxMove 0; the tracked case with feeds must
           report repriced yes and move the hydraulics (R3 dp, p_J1) relative
           to the twin;
  budget   maxPasses 1 must do one base solve and report NOT converged /
           repriced no; relaxation 0.5 must reach the same fixed point as
           relaxation 1 in more passes;
  refuse   a set of malformed declarations must fail loudly.
"""
import math
import os
import re
import subprocess
import sys
import tempfile

if len(sys.argv) != 3:
    raise SystemExit(__doc__)

exe, case = sys.argv[1], sys.argv[2]

# ---------------------------------------------------------------------------
# Independent PR76 + LBC (transcribed from the published defining equations,
# constants from the built-in component table).
# ---------------------------------------------------------------------------
R = 8.314462618
SQRT2 = 1.4142135623730951
OMEGA_A = 0.45723552892138218
OMEGA_B = 0.07779607390388846
ATM = 101325.0
ZC = 0.3074

# name: (MW g/mol, Tc K, Pc Pa, omega)
CT = {
    "methane": (16.043, 190.564, 45.992e5, 0.0115),
    "ethane": (30.070, 305.322, 48.722e5, 0.0995),
    "propane": (44.097, 369.834, 42.477e5, 0.1523),
}
NAMES = ["methane", "ethane", "propane"]
T_CASE = 300.0
GRID = [1.0e6, 2.5e6, 5.0e6, 8.0e6]
BASE_Z = [0.70, 0.20, 0.10]
FEED = {
    "G1": [0.90, 0.07, 0.03],
    "G2": [0.55, 0.30, 0.15],
}
TOPO = {"R1": ("G1", "J1"), "R2": ("G2", "J1"), "R3": ("J1", "E")}
SOURCES = {"G1": 0.020, "G2": 0.010, "J1": 0.005}
P_SINK = 3.0e6


def pr76_kappa(w):
    # PR76 standard kappa (omega <= 0.491 branch, all three components are)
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
    """Independent PR76: lowest-Gibbs Z, molar volume Vm, mixture molar mass."""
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


def normalise(z):
    s = sum(z)
    return [v / s for v in z]


def molar_mass(z):
    return sum(zi * CT[n][0] * 1.0e-3 for zi, n in zip(z, NAMES))


def fluid_table(z):
    z = normalise(z)
    out = []
    for p in GRID:
        Z, Vm, M = pr_state(z, T_CASE, p)
        out.append((M / Vm, lbc(T_CASE, Vm, z)))
    return out


def interp(vals, p):
    if p <= GRID[0]:
        return vals[0]
    if p >= GRID[-1]:
        return vals[-1]
    for i in range(len(GRID) - 1):
        if GRID[i] <= p <= GRID[i + 1]:
            t = (p - GRID[i]) / (GRID[i + 1] - GRID[i])
            return vals[i] + (vals[i + 1] - vals[i]) * t
    return vals[-1]


# ---------------------------------------------------------------------------
fails = []
nchecks = [0]


def check(name, ok, detail=""):
    nchecks[0] += 1
    if not ok:
        fails.append(f"{name} {detail}".strip())


def close(name, got, want, rtol, atol=0.0, detail=""):
    ok = abs(got - want) <= atol + rtol * abs(want)
    extra = f" got {got:.12g} want {want:.12g}" + (f" {detail}" if detail else "")
    check(name, ok, extra)


def close_vec(name, got, want, rtol, atol=1e-12):
    worst = max(abs(a - b) for a, b in zip(got, want))
    scale = max(abs(b) for b in want)
    check(name, worst <= atol + rtol * scale,
          f"got {['%.12g' % v for v in got]} want {['%.12g' % v for v in want]}")


PREFIX = "[chflow] "


def text_lines(out):
    return [l[len(PREFIX):] if l.startswith(PREFIX) else l
            for l in out.splitlines() if l.strip()]


def run(path):
    p = subprocess.run([exe, path], capture_output=True, text=True)
    return p.returncode, p.stdout, p.stderr


src = open(case).read()
rc, out, err = run(case)
check("original case returns 0", rc == 0, f"rc={rc} err={err[:200]}")
lines = text_lines(out)

base_rows = []
nodes = {}
pipes = {}
comp_rows = {}
comp_nodes = {}
zone_tab = {}
summary = None
steady = None

for l in lines:
    m = re.match(r"pvtTable p (\S+) rho (\S+) mu (\S+)$", l)
    if m:
        base_rows.append((float(m.group(1)), float(m.group(2)), float(m.group(3))))
        continue
    m = re.match(r"node (\S+) p (\S+)$", l)
    if m:
        nodes[m.group(1)] = float(m.group(2))
        continue
    m = re.match(r"pipe (\S+) Q (\S+) v (\S+) Re (\S+) f (\S+) dp (\S+)$", l)
    if m:
        pipes[m.group(1)] = {
            "Q": float(m.group(2)), "dp": float(m.group(6)),
            "line": l,
        }
        continue
    m = re.match(r"compositionTracking passes (\d+) maxMove (\S+) tolerance (\S+) "
                 r"converged (yes|no) repriced (yes|no) components (\d+) names ?(.*)$", l)
    if m:
        summary = {
            "passes": int(m.group(1)), "maxMove": float(m.group(2)),
            "tolerance": float(m.group(3)), "converged": m.group(4) == "yes",
            "repriced": m.group(5) == "yes", "components": int(m.group(6)),
            "names": m.group(7).split(),
        }
        continue
    m = re.match(r"compositionRow (\S+) up (\S+) q (\S+) rhoIn (\S+) M (\S+) "
                 r"nDot (\S+) pvt (zone|base) mole (.*)$", l)
    if m:
        comp_rows[m.group(1)] = {
            "up": m.group(2), "q": float(m.group(3)), "qStr": m.group(3),
            "rhoIn": float(m.group(4)), "M": float(m.group(5)),
            "nDot": float(m.group(6)), "pvt": m.group(7),
            "mole": [float(v) for v in m.group(8).split()],
        }
        continue
    m = re.match(r"compositionNode (\S+) feed (yes|no) mole (.*)$", l)
    if m:
        comp_nodes[m.group(1)] = {
            "feed": m.group(2) == "yes",
            "mole": [float(v) for v in m.group(3).split()],
        }
        continue
    m = re.match(r"compositionTable (\S+) p (\S+) rho (\S+) mu (\S+)$", l)
    if m:
        zone_tab.setdefault(m.group(1), []).append(
            (float(m.group(2)), float(m.group(3)), float(m.group(4))))
        continue
    m = re.match(r"steady solved: iterations=(\d+) residual=(\S+) \((.*)\)$", l)
    if m:
        steady = {"iterations": int(m.group(1)), "residual": float(m.group(2)),
                  "status": m.group(3)}
        continue

check("summary line parsed", summary is not None)
check("all 3 node lines parsed", set(nodes) == {"G1", "G2", "J1", "E"},
      str(sorted(nodes)))
check("all 3 pipe lines parsed", set(pipes) == {"R1", "R2", "R3"},
      str(sorted(pipes)))
check("all 3 compositionRow lines parsed", set(comp_rows) == {"R1", "R2", "R3"},
      str(sorted(comp_rows)))
check("all 4 compositionNode lines parsed",
      set(comp_nodes) == {"G1", "G2", "J1", "E"}, str(sorted(comp_nodes)))
check("steady solved line parsed", steady is not None)

# ---- base table: independent PR76 + LBC at the base composition ----
check("pvtTable row count == grid", len(base_rows) == len(GRID),
      f"got {len(base_rows)} want {len(GRID)}")
base_tab = fluid_table(BASE_Z)
for i, (p_got, rho_got, mu_got) in enumerate(base_rows):
    close(f"base table p[{i}]", p_got, GRID[i], 1e-12)
    close(f"base table rho[{i}] independent PR", rho_got, base_tab[i][0], 1e-9)
    close(f"base table mu[{i}] independent LBC", mu_got, base_tab[i][1], 1e-9)

# ---- zone tables: independent rebuild at each row's printed composition ----
check("zone tables exist for exactly the repriced rows",
      set(zone_tab) == {"R1", "R2", "R3"}, str(sorted(zone_tab)))
for name in ("R1", "R2", "R3"):
    rows = zone_tab.get(name, [])
    check(f"zone table {name} row count == grid", len(rows) == len(GRID),
          f"got {len(rows)}")
    z = normalise(comp_rows[name]["mole"])
    tab = fluid_table(z)
    for j, (p_got, rho_got, mu_got) in enumerate(rows):
        close(f"{name} zone p[{j}]", p_got, GRID[j], 1e-12)
        close(f"{name} zone rho[{j}] independent PR", rho_got, tab[j][0], 1e-9)
        close(f"{name} zone mu[{j}] independent LBC", mu_got, tab[j][1], 1e-9)
        check(f"{name} zone rho[{j}] positive finite",
              rho_got > 0.0 and math.isfinite(rho_got))
        check(f"{name} zone mu[{j}] positive finite",
              mu_got > 0.0 and math.isfinite(mu_got))

# ---- per-row rate book: polarity, M, rhoIn, nDot ----
check("every tracked row priced in a zone", all(
    comp_rows[k]["pvt"] == "zone" for k in comp_rows))
for name, row in comp_rows.items():
    frm, to = TOPO[name]
    q = row["q"]
    check(f"{name} upstream node matches flow polarity", row["up"] == (frm if q >= 0 else to),
          f"up={row['up']} q={q}")
    check(f"{name} compositionRow q equals pipe Q token",
          row["qStr"] == pipes[name]["line"].split()[3],
          f"{row['qStr']} vs {pipes[name]['line']}")
    check(f"{name} mole vector sums to 1",
          abs(sum(row["mole"]) - 1.0) <= 1e-12, f"sum={sum(row['mole'])}")
    z = normalise(row["mole"])
    close(f"{name} molar mass M == sum(z MW)", row["M"], molar_mass(z), 1e-12)
    tab = fluid_table(z)
    rho_want = interp([r for r, _ in tab], nodes[row["up"]])
    close(f"{name} rhoIn == independent table at upstream p", row["rhoIn"],
          rho_want, 1e-9)
    close(f"{name} nDot == |Q| rhoIn / M", row["nDot"],
          abs(q) * row["rhoIn"] / row["M"], 1e-9)

# ---- feeds: Dirichlet rows carry the declared feed exactly ----
close_vec("R1 mole == G1 feed", comp_rows["R1"]["mole"], FEED["G1"], 0.0, 1e-12)
close_vec("R2 mole == G2 feed", comp_rows["R2"]["mole"], FEED["G2"], 0.0, 1e-12)
check("G1 declared as feed", comp_nodes["G1"]["feed"])
check("G2 declared as feed", comp_nodes["G2"]["feed"])
check("J1 is a mixed node", not comp_nodes["J1"]["feed"])
check("E is a mixed node", not comp_nodes["E"]["feed"])
close_vec("node G1 mole == G1 feed", comp_nodes["G1"]["mole"], FEED["G1"], 0.0, 1e-12)
close_vec("node G2 mole == G2 feed", comp_nodes["G2"]["mole"], FEED["G2"], 0.0, 1e-12)

# ---- junction mixing at J1 by molar-flow conservation ----
base_rho_J1 = interp([r for r, _ in base_tab], nodes["J1"])
M_base = molar_mass(normalise(BASE_Z))
nDot_inj = SOURCES["J1"] * base_rho_J1 / M_base
num = [0.0, 0.0, 0.0]
den = 0.0
vol_num = [0.0, 0.0, 0.0]
vol_den = 0.0
mass_num = [0.0, 0.0, 0.0]
mass_den = 0.0
arriving = []
for name, row in comp_rows.items():
    frm, to = TOPO[name]
    sink = to if row["q"] >= 0 else frm
    if sink != "J1" or not row["nDot"] > 0.0:
        continue
    arriving.append(name)
    for c in range(3):
        num[c] += row["nDot"] * row["mole"][c]
        vol_num[c] += abs(row["q"]) * row["mole"][c]
        mass_num[c] += abs(row["q"]) * row["rhoIn"] * row["mole"][c]
    den += row["nDot"]
    vol_den += abs(row["q"])
    mass_den += abs(row["q"]) * row["rhoIn"]
for c in range(3):
    num[c] += nDot_inj * BASE_Z[c]
    vol_num[c] += SOURCES["J1"] * BASE_Z[c]
    mass_num[c] += SOURCES["J1"] * base_rho_J1 * BASE_Z[c]
den += nDot_inj
vol_den += SOURCES["J1"]
mass_den += SOURCES["J1"] * base_rho_J1
check("arriving rows at J1 are R1 and R2", sorted(arriving) == ["R1", "R2"],
      str(arriving))
expected = [v / den for v in num]
wrong_vol = [v / vol_den for v in vol_num]
wrong_mass = [v / mass_den for v in mass_num]
close_vec("compositionNode J1 == independent molar mixing",
          comp_nodes["J1"]["mole"], expected, 0.0, 1e-10)
d_vol = max(abs(a - b) for a, b in zip(wrong_vol, comp_nodes["J1"]["mole"]))
d_mass = max(abs(a - b) for a, b in zip(wrong_mass, comp_nodes["J1"]["mole"]))
check("volumetric-weighted mean is a different reading (pinned wrong)",
      d_vol > 1e-3, f"diff={d_vol:.6g}")
check("mass-flow-weighted mean is a different reading (pinned wrong)",
      d_mass > 1e-3, f"diff={d_mass:.6g}")
close_vec("row R3 carries the J1 mixture (fixed point)",
          comp_rows["R3"]["mole"], comp_nodes["J1"]["mole"], 0.0, 1e-11)
close_vec("node E carries the R3 composition (single arriving stream)",
          comp_nodes["E"]["mole"], comp_rows["R3"]["mole"], 0.0, 1e-14)

# ---- conservation ----
close("volumetric junction balance Q_R3 = Q_R1 + Q_R2 + Q_inj",
      pipes["R3"]["Q"], pipes["R1"]["Q"] + pipes["R2"]["Q"] + SOURCES["J1"],
      0.0, 1e-8)
for c in range(3):
    close(f"molar species {NAMES[c]} balance at J1",
          expected[c] * den, num[c], 0.0, 1e-11)
check("source rows deliver their declared rate",
      abs(comp_rows["R1"]["q"] - SOURCES["G1"]) < 1e-9
      and abs(comp_rows["R2"]["q"] - SOURCES["G2"]) < 1e-9,
      f"q1={comp_rows['R1']['q']} q2={comp_rows['R2']['q']}")

# ---- pressure field ----
check("sink node E held at declared pressure", abs(nodes["E"] - P_SINK) < 1e-6,
      f"pE={nodes['E']}")
check("feed pressures above J1 above sink",
      nodes["G1"] > nodes["J1"] > nodes["E"]
      and nodes["G2"] > nodes["J1"] > nodes["E"],
      f"G1={nodes['G1']} G2={nodes['G2']} J1={nodes['J1']} E={nodes['E']}")

# ---- bookkeeping ----
if summary is not None:
    check("tracking converged", summary["converged"])
    check("tracking repriced at least one row", summary["repriced"])
    check("pass budget honoured", 2 <= summary["passes"] < 60,
          f"passes={summary['passes']}")
    check("maxMove under tolerance",
          summary["maxMove"] <= summary["tolerance"],
          f"maxMove={summary['maxMove']} tol={summary['tolerance']}")
    check("tolerance echo", abs(summary["tolerance"] - 1e-12) <= 1e-24)
    check("component count", summary["components"] == 3)
    check("component names", summary["names"] == NAMES, str(summary["names"]))
if steady is not None:
    check("hydraulic solve converged", steady["status"] == "converged",
          steady["status"])
    check("hydraulic residual small", steady["residual"] < 1e-9,
          f"{steady['residual']}")


# ---------------------------------------------------------------------------
# Case-text surgery helpers for the gate / budget / refusal twins.
# ---------------------------------------------------------------------------
def no_comments(text):
    return "\n".join(l.split("//")[0] for l in text.splitlines())


def remove_block(text, key):
    i = text.index(key)
    b = text.index("{", i)
    depth = 0
    for j in range(b, len(text)):
        if text[j] == "{":
            depth += 1
        elif text[j] == "}":
            depth -= 1
            if depth == 0:
                return text[:i] + text[j + 1:]
    raise SystemExit(f"unbalanced block {key}")


def strip_node_compositions(text):
    # node entries look like `NAME { composition { ... } }`; the fluid's own
    # `compositional { composition { ... } temperature ... }` is not matched
    # because its `composition` is not the whole body of the enclosing block.
    return re.sub(r"\{\s*composition\s*\{[^}]*\}\s*\}", "{ }", text)


def run_text(text):
    with tempfile.TemporaryDirectory(prefix="cf_netcomp_") as d:
        p = os.path.join(d, "case.dict")
        with open(p, "w") as fh:
            fh.write(text)
        return run(p)


def parse_comp(lines_):
    """Minimal parse of the composition / node / pipe lines of a variant run."""
    out_ = {"rows": {}, "nodes": {}, "summary": None, "zone": {},
            "nodesP": {}}
    for l in lines_:
        m = re.match(r"node (\S+) p (\S+)$", l)
        if m:
            out_["nodesP"][m.group(1)] = float(m.group(2))
            continue
        m = re.match(r"compositionTracking passes (\d+) maxMove (\S+) tolerance (\S+) "
                     r"converged (yes|no) repriced (yes|no)", l)
        if m:
            out_["summary"] = {
                "passes": int(m.group(1)), "maxMove": float(m.group(2)),
                "converged": m.group(4) == "yes", "repriced": m.group(5) == "yes"}
            continue
        m = re.match(r"compositionRow (\S+) up (\S+) q (\S+) rhoIn (\S+) M (\S+) "
                     r"nDot (\S+) pvt (zone|base) mole (.*)$", l)
        if m:
            out_["rows"][m.group(1)] = {
                "pvt": m.group(7), "mole": [float(v) for v in m.group(8).split()]}
            continue
        m = re.match(r"compositionNode (\S+) feed (yes|no) mole (.*)$", l)
        if m:
            out_["nodes"][m.group(1)] = [float(v) for v in m.group(3).split()]
            continue
        m = re.match(r"compositionTable (\S+) ", l)
        if m:
            out_["zone"].setdefault(m.group(1), 0)
            out_["zone"][m.group(1)] += 1
            continue
    return out_


clean = no_comments(src)
twin_text = strip_node_compositions(remove_block(clean, "compositionTracking"))
base_text = strip_node_compositions(clean)

rc_t, out_t, err_t = run_text(twin_text)
check("twin (no block) returns 0", rc_t == 0, f"rc={rc_t} err={err_t[:200]}")
twin_lines = text_lines(out_t)
twin_body = "\n".join(twin_lines)
check("twin prints no composition lines",
      not any(l.startswith("composition") for l in twin_lines))

rc_b, out_b, err_b = run_text(base_text)
check("tracked base-composition twin returns 0", rc_b == 0,
      f"rc={rc_b} err={err_b[:200]}")
base_lines = text_lines(out_b)
stripped = "\n".join(l for l in base_lines if not l.startswith("composition"))
check("tracked base-composition twin byte-identical to plain twin on all non-composition lines",
      stripped.strip("\n") == twin_body.strip("\n"),
      "differs at: " + next((f"{a!r} vs {b!r}" for a, b in
                             zip(stripped.splitlines(), twin_lines)
                             if a != b), "line count"))
bparse = parse_comp(base_lines)
check("base twin summary parsed", bparse["summary"] is not None)
if bparse["summary"]:
    check("base twin converged", bparse["summary"]["converged"])
    check("base twin repriced no", not bparse["summary"]["repriced"])
    check("base twin maxMove 0", bparse["summary"]["maxMove"] == 0.0)
    check("base twin passes 2", bparse["summary"]["passes"] == 2,
          f"passes={bparse['summary']['passes']}")
check("base twin has no zone tables", not bparse["zone"], str(bparse["zone"]))
for name in ("R1", "R2", "R3"):
    check(f"base twin row {name} priced base",
          bparse["rows"].get(name, {}).get("pvt") == "base")
    close_vec(f"base twin row {name} carries base composition",
              bparse["rows"].get(name, {}).get("mole", [0, 0, 0]),
              normalise(BASE_Z), 0.0, 1e-15)
for name in ("G1", "G2", "J1", "E"):
    close_vec(f"base twin node {name} carries base composition",
              bparse["nodes"].get(name, [0, 0, 0]), normalise(BASE_Z), 0.0, 1e-15)

# ---- repricing must move the hydraulics against the plain twin ----
twin_pipes = {}
for l in twin_lines:
    m = re.match(r"pipe (\S+) Q (\S+) v (\S+) Re (\S+) f (\S+) dp (\S+)$", l)
    if m:
        twin_pipes[m.group(1)] = float(m.group(6))
check("twin R3 dp parsed", "R3" in twin_pipes)
if "R3" in twin_pipes:
    rel_dp = abs(pipes["R3"]["dp"] - twin_pipes["R3"]) / abs(twin_pipes["R3"])
    check("tracked R3 dp differs from the unrepriced twin by > 5%",
          rel_dp > 0.05, f"rel={rel_dp:.6g}")
twin_j1 = None
for l in twin_lines:
    m = re.match(r"node J1 p (\S+)$", l)
    if m:
        twin_j1 = float(m.group(1))
check("twin J1 pressure parsed", twin_j1 is not None)
if twin_j1 is not None:
    rel_p = abs(nodes["J1"] - twin_j1) / abs(twin_j1)
    check("tracked J1 pressure differs from the unrepriced twin by > 3e-4",
          rel_p > 3e-4, f"rel={rel_p:.6g}")
    check("tracked J1 pressure is the lower one (the methane-rich mix is lighter,"
          " so R3 costs less drop above the held sink)",
          nodes["J1"] < twin_j1, f"{nodes['J1']} vs {twin_j1}")
    check("tracked R3 drop is the smaller one",
          pipes["R3"]["dp"] < twin_pipes["R3"],
          f"{pipes['R3']['dp']} vs {twin_pipes['R3']}")

# ---- pass budget 1: base solve only, honestly NOT converged ----
mp1_text = clean.replace("maxPasses 60;", "maxPasses 1;")
rc_1, out_1, err_1 = run_text(mp1_text)
check("maxPasses 1 returns 0", rc_1 == 0, f"rc={rc_1} err={err_1[:200]}")
l1 = parse_comp(text_lines(out_1))
check("maxPasses 1 summary parsed", l1["summary"] is not None)
if l1["summary"]:
    check("maxPasses 1 passes == 1", l1["summary"]["passes"] == 1)
    check("maxPasses 1 reports NOT converged", not l1["summary"]["converged"])
    check("maxPasses 1 reports repriced no", not l1["summary"]["repriced"])
    check("maxPasses 1 maxMove 0", l1["summary"]["maxMove"] == 0.0)
check("maxPasses 1 has no zone tables", not l1["zone"])
for name in ("R1", "R2", "R3"):
    check(f"maxPasses 1 row {name} priced base",
          l1["rows"].get(name, {}).get("pvt") == "base")
    close_vec(f"maxPasses 1 row {name} carries base composition",
              l1["rows"].get(name, {}).get("mole", [0, 0, 0]),
              normalise(BASE_Z), 0.0, 1e-15)
twin_nodes = {}
for l in twin_lines:
    m = re.match(r"node (\S+) p (\S+)$", l)
    if m:
        twin_nodes[m.group(1)] = float(m.group(2))
check("twin node pressures parsed", set(twin_nodes) == {"G1", "G2", "J1", "E"})
check("maxPasses 1 node pressures equal the plain twin (one base solve)",
      all(abs(l1["nodesP"].get(k, 0.0) - v) < 1e-9 for k, v in twin_nodes.items()),
      f"{l1['nodesP']} vs {twin_nodes}")

# ---- relaxation 0.5: same fixed point, more passes ----
rl_text = (clean.replace("underRelaxation 1.0;", "underRelaxation 0.5;")
                .replace("maxPasses 60;", "maxPasses 200;"))
rc_r, out_r, err_r = run_text(rl_text)
check("relaxation 0.5 returns 0", rc_r == 0, f"rc={rc_r} err={err_r[:200]}")
lr = parse_comp(text_lines(out_r))
check("relaxation 0.5 summary parsed", lr["summary"] is not None)
if lr["summary"] and summary is not None:
    check("relaxation 0.5 converged", lr["summary"]["converged"])
    check("relaxation 0.5 repriced", lr["summary"]["repriced"])
    check("relaxation 0.5 needs more passes than pure Picard",
          lr["summary"]["passes"] > summary["passes"],
          f"{lr['summary']['passes']} vs {summary['passes']}")
close_vec("relaxation 0.5 reaches the same J1 composition",
          lr["nodes"]["J1"], comp_nodes["J1"]["mole"], 0.0, 1e-10)
for k in ("G1", "G2", "J1"):
    close(f"relaxation 0.5 same node pressure {k}", lr["nodesP"][k], nodes[k],
          1e-10)

# ---- refusals ----
def refuse(label, text, needle):
    rc_, out_, err_ = run_text(text)
    check(f"refuse {label}", rc_ != 0 and needle in (out_ + err_),
          f"rc={rc_} out={out_[:120]} err={err_[:200]}")


def block_span(text, key):
    i = text.index(key)
    b = text.index("{", i)
    depth = 0
    for j in range(b, len(text)):
        if text[j] == "{":
            depth += 1
        elif text[j] == "}":
            depth -= 1
            if depth == 0:
                return i, j + 1
    raise SystemExit(f"unbalanced block {key}")


def replace_block(text, key, replacement):
    a, b = block_span(text, key)
    return text[:a] + replacement + text[b:]


const_fluid = replace_block(clean, "fluid", "fluid\n{\n    rho 800;\n    mu 1e-3;\n}")
check("constant-fluid variant built", "rho 800;" in const_fluid)
refuse("compositionTracking on a constant-property fluid",
       strip_node_compositions(const_fluid), "needs a compositional fluid")
refuse("node composition without a compositional fluid",
       const_fluid, "declares a composition but the fluid has no compositional feed")
pvtab = replace_block(clean, "compositional",
                      "rho ( 9.0 24.0 54.0 100.0 );\n            "
                      "mu ( 1.06e-5 1.09e-5 1.20e-5 1.46e-5 );")
refuse("compositionTracking on a pvt table fluid",
       strip_node_compositions(pvtab), "needs a compositional fluid")
refuse("node composition without the tracking block",
       remove_block(clean, "compositionTracking"), "no compositionTracking block")
refuse("node composition omits a component",
       clean.replace("G1 { composition { methane 0.90; ethane 0.07; propane 0.03; } }",
                     "G1 { composition { methane 0.90; ethane 0.10; } }"),
       "omits component 'propane'")
refuse("node composition names an unknown component",
       clean.replace("G1 { composition { methane 0.90; ethane 0.07; propane 0.03; } }",
                     "G1 { composition { methane 0.90; ethane 0.07; propane 0.03;"
                     " butane 0.01; } }"),
       "not a component of the fluid's base composition")
refuse("node composition negative fraction",
       clean.replace("methane 0.90; ethane 0.07; propane 0.03;",
                     "methane 0.97; ethane -0.07; propane 0.10;"),
       "non-negative")
refuse("node composition sums to zero",
       clean.replace("methane 0.90; ethane 0.07; propane 0.03;",
                     "methane 0; ethane 0; propane 0;"),
       "sums to zero")
refuse("node composition entry is a block, not a number",
       clean.replace("ethane 0.07;", "ethane { fraction 0.07; }"),
       "must be a mole fraction")
refuse("compositionTracking with a liveFlash fluid",
       clean.replace("phase stable;", "phase stable; liveFlash true;"),
       "generated-table path")
refuse("compositionTracking maxPasses 0",
       clean.replace("maxPasses 60;", "maxPasses 0;"),
       "maxPasses must be at least 1")
refuse("compositionTracking tolerance 0",
       clean.replace("tolerance 1e-12;", "tolerance 0.0;"),
       "mole-fraction move")
refuse("compositionTracking underRelaxation > 1",
       clean.replace("underRelaxation 1.0;", "underRelaxation 1.5;"),
       "underRelaxation outside (0, 1]")
refuse("compositionTracking unknown key",
       clean.replace("maxPasses 60;", "maxPasses 60;\n    bogus 1;"),
       "is not one of maxPasses")
refuse("compositionTracking nested with thermalCoupling",
       clean.replace("compositionTracking\n{", "thermalCoupling { enabled true; }\ncompositionTracking\n{"),
       "composes with thermalCoupling")
refuse("node composition on a node no pipe touches",
       clean.replace("E  { pressure 3.0e6; }",
                     "E  { pressure 3.0e6; }\n    ISO { composition { methane 0.7;"
                     " ethane 0.2; propane 0.1; } }"),
       "no pipe touches")

if fails:
    print(f"FAIL {len(fails)} checks:")
    for f in fails:
        print("  -", f)
    sys.exit(1)
print(f"PASS {nchecks[0]} checks: network composition tracking base/zone tables + "
      "rates + mixing + conservation + gate + budget + relaxation + 16 refusals")
