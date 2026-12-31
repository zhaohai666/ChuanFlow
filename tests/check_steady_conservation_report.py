#!/usr/bin/env python3
"""5.728 (CONSREP): independent verification of the unified steady conservation
report.

`conservationReport { enable true; }` appends one ledger of the three budgets a
converged steady network can state from its own solved stream field -- mass
(kg/s), species (per tracer or composition component) and energy (W, only when
the 5.400 thermal coupling ran) -- all in one row shape with one identity:

    residual = inflow + source - outflow
    relative = |residual| / max(inflow + outflow + |source|, tiny)

The boundary is the fixed-pressure nodes, the interior every free node with
its declared injection. The checker holds the report to that statement:

  A. Main case (two wellheads with two tracer labels -> manifold -> fixed-
     pressure outlet). The report is re-derived from the case text and the
     printed pipe rates -- never from the report itself -- for mass
     (rho*(Q1+Q2) in, rho*Q3 out) and for both tracer rows (the declared label
     |Q| at its pipe is the source, |Q|*c(Q3) the outflow, c from the
     flow-weighted mix at the manifold the `pipeTracer` lines print). Every
     printed inflow/outflow/source is pinned to that re-derivation, the
     identity closes to machine rounding, and no energy row exists without a
     thermal coupling.

  B. Gating: the deck without the block prints no conservation token; the
     enabled output with the conservation lines removed IS the plain run byte
     for byte; `enable false;` is byte-identical to the plain run.

  C. Boundary-supply twin (two fixed-pressure nodes, one pipe, no source):
     inflow and outflow are both non-zero and equal, source is zero.

  D. Black-oil thermal coupling (tests/cases/steadyThermalCoupledBo): mass
     closes (the black-oil mass rate is the same per sm3 at every node) and
     the energy row is re-derived from the printed `thermalEnd` mdot/cp/Tin/
     Tout lines. With every stream on one c_p the energy budget closes to
     machine rounding; with the shipped mixed c_p (2000 on one well, 2400
     elsewhere) the residual is NOT zero and equals T_MIX*(W_in - W_out) at
     the mixing node -- the gap is the model's own cp-weighting, measured.

  E. Composition tracking (tests/cases/networkCompositionTracking): one molar
     species row per component. The printed outflow is re-derived from the
     printed `compositionRow` R3 nDot and mole vector, the molar residual is
     the volumetric-junction gap the 5.507 transport leaves (reported, not
     hidden: strictly positive, below 2%), identical in relative terms for
     all three components.

  F. Refusals: a non-boolean `enable`, an unknown key, a fixed-pressure node
     that also declares an external rate, a separator row, and a leak orifice.

usage: check_steady_conservation_report.py [exe] [main case.dict]
"""
import os
import re
import shutil
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
DEFAULT_EXE = "/Users/haizai/project/ChuanFlow/build/src/1d/apps/chflow-1d-steady"
CASES = os.path.join(HERE, "cases")
EXE = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else DEFAULT_EXE
MAIN = (os.path.abspath(sys.argv[2]) if len(sys.argv) > 2
        else os.path.join(CASES, "steadyConservationReport", "case.dict"))

fails = []
accepted = 0
nrefused = 0


def check(name, cond, detail=""):
    global accepted
    print(f"{'ok:  ' if cond else 'FAIL:'} {name} {detail}")
    if cond:
        accepted += 1
    else:
        fails.append(name)


def near(got, want, rtol=1e-12, atol=1e-15):
    return abs(got - want) <= rtol * max(abs(want), 1.0) + atol


def run(text, tag="case"):
    d = tempfile.mkdtemp()
    try:
        path = os.path.join(d, tag + ".dict")
        with open(path, "w", encoding="utf-8") as f:
            f.write(text)
        p = subprocess.run([EXE, path], capture_output=True, text=True, cwd=d)
        return p.returncode, (p.stdout or "") + (p.stderr or "")
    finally:
        shutil.rmtree(d, ignore_errors=True)


def tok_lines(out):
    for line in out.splitlines():
        t = line.replace("[chflow]", "").split()
        if t:
            yield t


def parse_report(out):
    rep = {"header": None, "rows": {}, "lines": []}
    for t in tok_lines(out):
        if t[0] != "conservation":
            continue
        rep["lines"].append(" ".join(t))
        if len(t) > 1 and t[1] == "report":
            d = {}
            i = 2
            while i + 1 < len(t):
                d[t[i]] = t[i + 1]
                i += 2
            rep["header"] = d
            continue
        law = t[1]
        if law == "species":
            name = t[2]
            rest = t[3:]
        else:
            name = ""
            rest = t[2:]
        vals = {}
        for i in range(0, len(rest) - 1, 2):
            vals[rest[i]] = float(rest[i + 1])
        rep["rows"][(law, name)] = vals
    return rep


def parse_pipes(out):
    pipes = {}
    for t in tok_lines(out):
        if t[0] == "pipe" and len(t) >= 4 and t[2] == "Q":
            pipes[t[1]] = float(t[3])
    return pipes


def parse_thermal_ends(out):
    ends = {}
    for t in tok_lines(out):
        if t[0] == "thermalEnd":
            d = {}
            i = 2
            while i + 1 < len(t):
                d[t[i]] = float(t[i + 1])
                i += 2
            ends[t[1]] = d
    return ends


def parse_thermal_nodes(out):
    nodes = {}
    for t in tok_lines(out):
        if t[0] == "thermalNode":
            nodes[t[1]] = float(t[3])
    return nodes


def parse_comp_rows(out):
    rows = {}
    for t in tok_lines(out):
        if t[0] == "compositionRow":
            d = {}
            i = 2
            mole = []
            while i < len(t):
                if t[i] == "mole":
                    mole = [float(x) for x in t[i + 1:]]
                    break
                d[t[i]] = t[i + 1]
                i += 2
            rows[t[1]] = {"up": d.get("up"), "q": float(d.get("q")),
                          "nDot": float(d.get("nDot")), "mole": mole}
    return rows


def parse_tracer_line(out, kind, name):
    """`pipeTracer T1: P1 1 P2 0 P3 0.666...` -> {'P1': 1.0, ...}."""
    for t in tok_lines(out):
        if t[0] == kind and t[1] == name + ":":
            d = {}
            for i in range(2, len(t) - 1, 2):
                try:
                    d[t[i]] = float(t[i + 1])
                except ValueError:
                    d[t[i]] = t[i + 1]
            return d
    return None


def is_cons_line(line):
    return line.replace("[chflow]", "").strip().startswith("conservation")


def check_ident(name, row):
    """Every row obeys residual = inflow + source - outflow and the relative
    definition; pin both against the printed operands."""
    res = row["inflow"] + row["source"] - row["outflow"]
    scale = row["inflow"] + row["outflow"] + abs(row["source"])
    want_rel = 0.0 if row["residual"] == 0.0 else abs(row["residual"]) / max(scale, 1e-300)
    check(f"{name}: residual == inflow + source - outflow",
          near(row["residual"], res, 1e-12, 1e-18),
          f"{row['residual']!r} vs {res!r}")
    check(f"{name}: relative == |residual| / (in+out+|source|)",
          near(row["relative"], want_rel, 1e-12, 0.0),
          f"{row['relative']!r} vs {want_rel!r}")


# ===========================================================================
# A. main case: mass + two tracer species, no energy
# ===========================================================================
main_src = open(MAIN, encoding="utf-8").read()
rc, out = run(main_src)
check("A: main case converged", rc == 0 and "converged" in out)
rep = parse_report(out)
h = rep["header"]
check("A: header parsed", h is not None)
if h:
    check("A: header nodes 4 pipes 3 boundaryNodes 1 species 2 energy no",
          h.get("nodes") == "4" and h.get("pipes") == "3"
          and h.get("boundaryNodes") == "1" and h.get("species") == "2"
          and h.get("energy") == "no", str(h))

RHO = 850.0
Q = parse_pipes(out)
check("A: pipe rates parsed", set(Q) == {"P1", "P2", "P3"}, str(Q))
Q1, Q2, Q3 = Q["P1"], Q["P2"], Q["P3"]

m = rep["rows"].get(("mass", ""))
check("A: mass row present", m is not None)
if m:
    check("A: mass has no upstream boundary supply (inflow 0)", m["inflow"] == 0.0)
    check("A: mass outflow == rho*Q(P3)", near(m["outflow"], RHO * Q3, 1e-12, 1e-12),
          f"{m['outflow']!r} vs {RHO * Q3!r}")
    check("A: mass source == rho*(Q1+Q2)", near(m["source"], RHO * (Q1 + Q2), 1e-12, 1e-12))
    check("A: mass closes (relative <= 1e-12)", abs(m["relative"]) <= 1e-12,
          f"{m['relative']!r}")
    check_ident("A mass", m)

pt1 = parse_tracer_line(out, "pipeTracer", "T1")
pt2 = parse_tracer_line(out, "pipeTracer", "T2")
check("A: pipeTracer lines parsed", pt1 is not None and pt2 is not None)
for name, inj_a, inj_b, pt in (("T1", 1.0, 0.0, pt1), ("T2", 0.0, 1.0, pt2)):
    row = rep["rows"].get(("species", "tracer:" + name))
    check(f"A: species tracer:{name} row present", row is not None)
    if row is None or pt is None:
        continue
    c_mix = (abs(Q1) * inj_a + abs(Q2) * inj_b) / (abs(Q1) + abs(Q2))
    check(f"A: {name} printed pipeTracer carries the mix",
          near(pt["P1"], inj_a, 1e-12) and near(pt["P2"], inj_b, 1e-12)
          and near(pt["P3"], c_mix, 1e-12))
    check(f"A: {name} inflow 0 (no boundary supply)", row["inflow"] == 0.0)
    check(f"A: {name} source == |Q(P1 or P2)| labelled",
          near(row["source"], abs(Q1) * inj_a + abs(Q2) * inj_b, 1e-12),
          f"{row['source']!r}")
    check(f"A: {name} outflow == |Q(P3)|*c(P3)",
          near(row["outflow"], abs(Q3) * pt["P3"], 1e-12),
          f"{row['outflow']!r} vs {abs(Q3) * pt['P3']!r}")
    check(f"A: {name} closes (relative <= 1e-12)", abs(row["relative"]) <= 1e-12,
          f"{row['relative']!r}")
    check_ident(f"A {name}", row)
check("A: no energy row without thermal coupling",
      ("energy", "") not in rep["rows"]
      and not any(l.startswith("conservation energy") for l in rep["lines"]))

# ===========================================================================
# B. gating: absent / disabled block prints nothing and moves no other byte
# ===========================================================================
no_block = re.sub(r"conservationReport\s*\{[^}]*\}\s*\n", "", main_src, count=1)
check("B: block removed from the main deck", no_block != main_src)
rc0, out0 = run(no_block, "plain")
check("B: plain run converges and prints no conservation token",
      rc0 == 0 and "conservation" not in out0)
plain_lines = out0.splitlines()
on_lines = [l for l in out.splitlines() if not is_cons_line(l)]
check("B: enabled output minus conservation lines == plain output",
      on_lines == plain_lines,
      f"{len(on_lines)} vs {len(plain_lines)} lines")
disabled = main_src.replace("conservationReport { enable true; }",
                            "conservationReport { enable false; }", 1)
rc1, out1 = run(disabled, "disabled")
check("B: enable false is byte-identical to the plain run",
      rc1 == 0 and out1 == out0)

# ===========================================================================
# C. boundary supply: two fixed-pressure nodes, one pipe, no source
# ===========================================================================
BS = """fluid { rho 850; mu 0.1; }
nodes { A { pressure 2.0e6; } B { pressure 1.0e6; } }
pipes { P { from A; to B; length 1000; diameter 0.05; roughness 0; elevation 0; } }
conservationReport { enable true; }
solve { maxIter 100; tol 1e-12; }
"""
rc, out = run(BS, "boundary")
rc_bs, out_bs = rc, out
rb = parse_report(out)
hb = rb["header"]
check("C: boundary-supply deck converged", rc == 0)
check("C: header boundaryNodes 2 species 0 energy no",
      hb is not None and hb.get("boundaryNodes") == "2"
      and hb.get("species") == "0" and hb.get("energy") == "no", str(hb))
mb = rb["rows"].get(("mass", ""))
Qbs = parse_pipes(out)
check("C: mass row and pipe rate parsed",
      mb is not None and "P" in Qbs)
if mb and "P" in Qbs:
    q = Qbs["P"]
    # Q is printed with ~12 significant digits, so allow 1e-10 on this
    # comparison; the closure check below stays at 1e-12.
    check("C: inflow == rho*Q at the supplying boundary",
          near(mb["inflow"], RHO * q, 1e-10, 1e-12), f"{mb['inflow']!r}")
    check("C: outflow == rho*Q at the receiving boundary",
          near(mb["outflow"], RHO * q, 1e-10, 1e-12), f"{mb['outflow']!r}")
    check("C: source == 0 (no declared injection)", mb["source"] == 0.0)
    check("C: mass closes (relative <= 1e-12)", abs(mb["relative"]) <= 1e-12)
    check_ident("C mass", mb)

# ===========================================================================
# D. black-oil thermal coupling: mass + energy, mixed-cp gap measured
# ===========================================================================
def with_report(src):
    return re.sub(r"(?m)^solve\b", "conservationReport { enable true; }\nsolve",
                  src, count=1)


BO = with_report(open(os.path.join(CASES, "steadyThermalCoupledBo", "case.dict"),
                      encoding="utf-8").read())
rc, out = run(BO, "bo")
check("D: black-oil thermal deck converged", rc == 0 and "converged" in out)
rb = parse_report(out)
hb = rb["header"]
check("D: header boundaryNodes 3 species 0 energy yes",
      hb is not None and hb.get("boundaryNodes") == "3"
      and hb.get("species") == "0" and hb.get("energy") == "yes", str(hb))
ends = parse_thermal_ends(out)
tnodes = parse_thermal_nodes(out)
check("D: thermalEnd / thermalNode lines parsed",
      set(ends) == {"H", "C", "L"} and "MIX" in tnodes, f"{sorted(ends)}")

if set(ends) == {"H", "C", "L"} and "MIX" in tnodes:
    H, C, L = ends["H"], ends["C"], ends["L"]
    m = rb["rows"].get(("mass", ""))
    if m:
        check("D: mass inflow == mdot(H)+mdot(C)",
              near(m["inflow"], H["mdot"] + C["mdot"], 1e-12, 1e-12))
        check("D: mass outflow == mdot(L)",
              near(m["outflow"], L["mdot"], 1e-12, 1e-12))
        check("D: mass source == 0", m["source"] == 0.0)
        check("D: black-oil mass closes (relative <= 1e-12)",
              abs(m["relative"]) <= 1e-12, f"{m['relative']!r}")
        check_ident("D mass", m)
    e = rb["rows"].get(("energy", ""))
    check("D: energy row present", e is not None)
    if e:
        inflow = H["mdot"] * H["cp"] * H["Tin"] + C["mdot"] * C["cp"] * C["Tin"]
        outflow = L["mdot"] * L["cp"] * L["Tout"]
        source = sum(x["mdot"] * x["cp"] * (x["Tout"] - x["Tin"])
                     for x in (H, C, L))
        check("D: energy inflow re-derived from thermalEnd",
              near(e["inflow"], inflow, 1e-12, 1e-6), f"{e['inflow']!r} vs {inflow!r}")
        check("D: energy outflow re-derived from thermalEnd",
              near(e["outflow"], outflow, 1e-12, 1e-6))
        check("D: energy source == sum m cp (Tout-Tin)",
              near(e["source"], source, 1e-12, 1e-6))
        check("D: energy residual is the measured cp-weighting gap",
              abs(e["relative"]) > 1e-6, f"{e['relative']!r}")
        win = H["mdot"] * H["cp"] + C["mdot"] * C["cp"]
        wout = L["mdot"] * L["cp"]
        want = tnodes["MIX"] * (win - wout)
        check("D: residual == T_MIX*(W_in - W_out) at the mixing node",
              near(e["residual"], want, 1e-9, 1e-6), f"{e['residual']!r} vs {want!r}")
        check_ident("D energy", e)

    # uniform-cp twin: one c_p everywhere -> the budget closes
    bo_u = BO.replace("heatCapacity 2000;", "heatCapacity 2400;")
    check("D: uniform-cp twin differs from the shipped deck", bo_u != BO)
    rc, out_u = run(bo_u, "bo_uniform")
    rb_u = parse_report(out_u)
    e_u = rb_u["rows"].get(("energy", ""))
    check("D: uniform-cp twin converged with an energy row",
          rc == 0 and e_u is not None)
    if e_u:
        check("D: uniform-cp energy closes (relative <= 1e-12)",
              abs(e_u["relative"]) <= 1e-12, f"{e_u['relative']!r}")
        check_ident("D uniform energy", e_u)
    m_u = rb_u["rows"].get(("mass", ""))
    check("D: uniform-cp twin mass still closes",
          m_u is not None and abs(m_u["relative"]) <= 1e-12)

# ===========================================================================
# E. composition tracking: one molar row per component
# ===========================================================================
CO = with_report(open(os.path.join(CASES, "networkCompositionTracking", "case.dict"),
                      encoding="utf-8").read())
rc, out = run(CO, "comp")
check("E: composition deck converged", rc == 0 and "converged" in out)
rcp = parse_report(out)
hcp = rcp["header"]
check("E: header species 3 energy no",
      hcp is not None and hcp.get("species") == "3"
      and hcp.get("energy") == "no", str(hcp))
rows_c = parse_comp_rows(out)
check("E: compositionRow R3 parsed", "R3" in rows_c and len(rows_c["R3"]["mole"]) == 3)
comp_names = ["component:methane", "component:ethane", "component:propane"]
rels = []
if "R3" in rows_c:
    r3 = rows_c["R3"]
    for c, nm in enumerate(comp_names):
        row = rcp["rows"].get(("species", nm))
        check(f"E: {nm} row present", row is not None)
        if row is None:
            continue
        want_out = r3["nDot"] * r3["mole"][c]
        check(f"E: {nm} outflow == nDot(R3)*x(R3)",
              near(row["outflow"], want_out, 1e-12), f"{row['outflow']!r} vs {want_out!r}")
        check(f"E: {nm} inflow 0 (one boundary in, nothing supplied there)",
              row["inflow"] == 0.0)
        check(f"E: {nm} source > 0 (declared injections)", row["source"] > 0.0)
        check(f"E: {nm} residual == source - outflow",
              near(row["residual"], row["source"] - row["outflow"], 1e-12, 1e-12))
        check_ident(f"E {nm}", row)
        check(f"E: {nm} closure gap is reported (0 < relative < 0.02)",
              0.0 < row["relative"] < 0.02, f"{row['relative']!r}")
        rels.append(row["relative"])
check("E: all components share one relative gap",
      len(rels) == 3 and max(rels) - min(rels) <= 1e-12, str(rels))

# ===========================================================================
# F. refusals that stay loud
# ===========================================================================
def refused(tag, text, needle):
    global nrefused
    rc, out = run(text, "bad_" + tag)
    ok = rc != 0 and needle in out
    if ok:
        nrefused += 1
    check(f"F: refuse {tag}", ok, out.strip().splitlines()[-1][:140] if out else "")


refused("non-boolean enable",
        main_src.replace("conservationReport { enable true; }",
                         "conservationReport { enable maybe; }", 1),
        "enable must be true or false")
refused("unknown key",
        main_src.replace("conservationReport { enable true; }",
                         "conservationReport { enable true; bogus 1; }", 1),
        "unknown key 'bogus'")
fixed_src = no_block.replace(
    "solve\n", "conservationReport { enable true; }\nsolve\n", 1)
fixed_src = fixed_src.replace(
    "well2 { node W2; rate 0.001; }",
    "well2 { node W2; rate 0.001; }\n    well3 { node Outlet; rate 0.0005; }", 1)
refused("external rate on a fixed-pressure node", fixed_src,
        "fixed-pressure boundary")
sep_src = with_report(open(os.path.join(CASES, "networkSeparatorRow", "case.dict"),
                           encoding="utf-8").read())
refused("separator row", sep_src, "separator row")
leak_src = no_block.replace(
    "P3 { from M;  to Outlet; length 800; diameter 0.05; roughness 0; elevation 0; }",
    "P3 { from M;  to Outlet; length 800; diameter 0.05; roughness 0; elevation 0;\n"
    "         leak { on 1; diameter 0.01; Cd 0.6; } }", 1)
leak_src = leak_src.replace(
    "solve\n", "conservationReport { enable true; }\nsolve\n", 1)
refused("leak orifice", leak_src, "leak orifice")

print(f"\n{accepted} accepted criteria; {nrefused}/5 refusals honoured")
if fails:
    print("FAILED:", ", ".join(fails))
    sys.exit(1)
print("ALL PASS")
