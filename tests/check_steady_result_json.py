#!/usr/bin/env python3
"""5.730 (STDRES) -- unified structured result document checker.

`output { json <path>; }` in chflow-1d-steady writes one JSON document
(kind chuanflow-steady-result) built from the same in-memory structs the
stdout lines print from. The checker holds the document against the printed
text on three cases and checks the contract:

  A. minimal constant-fluid steady deck -- envelope only (kind / version /
     meta / status / tables), no optional sections; status equals the printed
     `steady solved:` line; node/pipe tables equal the printed `node` / `pipe`
     lines; table envelopes are uniform (kind chuanflow-results-table, version
     1, column descriptors, row key set == column key set).

  B. the 5.728 conservation case + 5.729 compatibilityReport -- optional
     tracers / conservation / compatibility sections appear and equal the
     printed `nodeTracer` / `pipeTracer` / `conservation` / `compatibility`
     lines; no thermal section.

  C. the 5.400 black-oil thermal case + all blocks -- thermal section equals
     the printed `thermalCoupling` / `thermalNode` / `thermalEnd` lines;
     conservation carries the energy row; compatibility carries its rows.

  E. the 5.507 composition-tracking case -- composition section equals the
     printed `compositionTracking` / `compositionRow` / `compositionNode`
     lines (one mole:<component> column per component).

  D. contract: stdout byte-identical with and without the output block; two
     runs write byte-identical JSON; absent block writes no file; an
     unopenable path is refused loud; no NaN/Infinity JSON tokens ever
     (non-finite -> null).

Usage: python3 tests/check_steady_result_json.py [exe]
"""
import json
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

fails = []
accepted = 0


def check(name, cond, detail=""):
    global accepted
    print(f"{'ok:  ' if cond else 'FAIL:'} {name} {detail}")
    if cond:
        accepted += 1
    else:
        fails.append(name)


def near(got, want, rtol=1e-11, atol=1e-14):
    if got is None or want is None:
        return got is want
    return abs(got - want) <= rtol * max(abs(want), 1.0) + atol


def run_text(text, tag="case"):
    d = tempfile.mkdtemp()
    try:
        path = os.path.join(d, tag + ".dict")
        with open(path, "w", encoding="utf-8") as f:
            f.write(text)
        p = subprocess.run([EXE, path], capture_output=True, text=True, cwd=d)
        return p.returncode, (p.stdout or "") + (p.stderr or ""), d
    except Exception:
        shutil.rmtree(d, ignore_errors=True)
        raise


def tok_lines(out):
    for line in out.splitlines():
        t = line.replace("[chflow]", "").split()
        if t:
            yield t


def load_json_strict(path):
    """Parse the file rejecting NaN/Infinity tokens (they must be null)."""
    with open(path, encoding="utf-8") as f:
        text = f.read()

    def bad(tok):
        raise ValueError("non-standard JSON token: " + tok)

    return json.loads(text, parse_constant=bad), text


# ---------------------------------------------------------------------------
# stdout parsers
# ---------------------------------------------------------------------------
def parse_nodes(out):
    d = {}
    for t in tok_lines(out):
        if t[0] == "node" and len(t) >= 4 and t[2] == "p":
            d[t[1]] = float(t[3])
    return d


def parse_pipes(out):
    d = {}
    for t in tok_lines(out):
        if t[0] == "pipe" and len(t) >= 4:
            rec = {}
            for i in range(2, len(t) - 1, 2):
                try:
                    rec[t[i]] = float(t[i + 1])
                except ValueError:
                    rec[t[i]] = t[i + 1]
            d[t[1]] = rec
    return d


def parse_solved(out):
    for t in tok_lines(out):
        if t[0] == "steady" and t[1] == "solved:":
            rec = {}
            for x in t[2:]:
                if "=" in x:
                    k, v = x.split("=", 1)
                    rec[k] = v
            return rec
    return None


def parse_thermal_coupling(out):
    for t in tok_lines(out):
        if t[0] == "thermalCoupling":
            rec = {}
            i = 1
            while i + 1 < len(t):
                rec[t[i]] = t[i + 1]
                i += 2
            return rec
    return None


def parse_thermal_nodes(out):
    d = {}
    for t in tok_lines(out):
        if t[0] == "thermalNode" and len(t) >= 6 and t[2] == "T":
            d[t[1]] = (float(t[3]), t[5])
    return d


def parse_thermal_ends(out):
    d = {}
    for t in tok_lines(out):
        if t[0] == "thermalEnd" and len(t) >= 4:
            rec = {}
            for i in range(2, len(t) - 1, 2):
                rec[t[i]] = float(t[i + 1])
            d[t[1]] = rec
    return d


def parse_tracer_transport(out):
    for t in tok_lines(out):
        if t[0] == "tracer" and t[1] == "transport:":
            rec = {}
            for i in range(2, len(t) - 1, 2):
                rec[t[i]] = t[i + 1]
            return rec
    return None


def parse_tracer_map(out, kind):
    """`nodeTracer T1: W1 bnd W2 0.5 ...` -> {slot: {name: float|None}}."""
    d = {}
    for t in tok_lines(out):
        if t[0] == kind and t[1].endswith(":"):
            slot = t[1][:-1]
            rec = {}
            for i in range(2, len(t) - 1, 2):
                v = t[i + 1]
                rec[t[i]] = None if v == "bnd" else float(v)
            d[slot] = rec
    return d


def parse_conservation(out):
    rows = []
    header = None
    for t in tok_lines(out):
        if t[0] != "conservation":
            continue
        if t[1] == "report":
            header = {}
            for i in range(2, len(t) - 1, 2):
                header[t[i]] = t[i + 1]
        elif t[1] in ("mass", "species", "energy"):
            law = t[1]
            name = ""
            rest = t[2:]
            if law == "species":
                name = t[2]
                rest = t[3:]
            vals = {}
            for i in range(0, len(rest) - 1, 2):
                vals[rest[i]] = float(rest[i + 1])
            rows.append({"law": law, "name": name, **vals})
    return header, rows


def parse_compat_features(out):
    mode = None
    rows = []
    for line in out.splitlines():
        m = re.match(r"^\[chflow\] compatibility matrix mode (\S+) features (\d+)\s*$",
                     line.strip())
        if m:
            mode = m.group(1)
            continue
        m = re.match(r"^\[chflow\] compatibility feature (\S+) declared (yes|no) cell "
                     r"(supported|refused)(?: \"([^\"]*)\")?\s*$", line.strip())
        if m:
            rows.append({"feature": m.group(1), "declared": m.group(2) == "yes",
                         "cell": m.group(3), "reason": m.group(4)})
    return mode, rows


# ---------------------------------------------------------------------------
# unified table envelope checks
# ---------------------------------------------------------------------------
def check_table(tag, tbl, expect_cols):
    check(f"{tag}: kind/version envelope",
          tbl.get("kind") == "chuanflow-results-table" and tbl.get("version") == 1,
          f"{tbl.get('kind')} v{tbl.get('version')}")
    cols = tbl.get("columns")
    ok_cols = (isinstance(cols, list) and len(cols) == len(expect_cols)
               and all(set(c.keys()) == {"key", "label", "unit"} for c in cols)
               and [c["key"] for c in cols] == expect_cols)
    check(f"{tag}: columns are exactly {expect_cols}", ok_cols,
          str([c.get("key") for c in cols]) if isinstance(cols, list) else str(cols))
    rows = tbl.get("rows")
    check(f"{tag}: rows is a list", isinstance(rows, list))
    if isinstance(cols, list) and isinstance(rows, list):
        keys = {c["key"] for c in cols}
        bad = [r for r in rows if set(r.keys()) != keys]
        check(f"{tag}: every row carries exactly the column keys", not bad,
              f"{len(bad)} bad rows")
        # unit-bearing columns (non-empty unit) must carry a number or null
        unit_cols = [c["key"] for c in cols if c["unit"]]
        non_num = []
        for r in rows:
            for k in unit_cols:
                v = r[k]
                if v is not None and not isinstance(v, (int, float)):
                    non_num.append((r.get("name"), k, v))
        check(f"{tag}: dimensioned columns are numbers or null", not non_num,
              str(non_num[:2]))


def by_name(rows):
    return {r["name"]: r for r in rows}


# ===========================================================================
# A. minimal constant-fluid steady deck: envelope only
# ===========================================================================
DECK_A = """fluid { rho 850; mu 0.1; }
nodes { A { pressure 2.0e6; } B { pressure 1.0e6; } }
pipes { P { from A; to B; length 1000; diameter 0.05; roughness 0; elevation 0; } }
output { json __JSON__; }
solve { maxIter 100; tol 1e-12; }
"""
dA = tempfile.mkdtemp()
try:
    pathA = os.path.join(dA, "result.json")
    rcA, outA, _d = run_text(DECK_A.replace("__JSON__", pathA), "min")
    shutil.rmtree(_d, ignore_errors=True)
    check("A: minimal deck converged", rcA == 0 and "converged" in outA)
    docA, textA = load_json_strict(pathA)
    check("A: kind is chuanflow-steady-result v1",
          docA.get("kind") == "chuanflow-steady-result" and docA.get("version") == 1)
    check("A: envelope keys are exactly kind/version/meta/status/tables",
          list(docA.keys()) == ["kind", "version", "meta", "status", "tables"],
          str(list(docA.keys())))
    meta = docA.get("meta", {})
    check("A: meta kernel/unitSystem/mode/fluid/counts",
          meta.get("kernel") == "chflow-1d-steady" and meta.get("unitSystem") == "SI"
          and meta.get("mode") == "steady" and meta.get("fluid") == "constant-fluid"
          and meta.get("nodes") == 2 and meta.get("pipes") == 1, str(meta))
    solved = parse_solved(outA)
    st = docA.get("status", {})
    check("A: status converged/iterations equal the printed steady solved line",
          st.get("converged") is True and solved is not None
          and st.get("iterations") == int(solved["iterations"])
          and near(st.get("relativeResidual"), float(solved["residual"]), 1e-11, 1e-15),
          f"{st.get('iterations')} vs {solved}")
    check("A: status newtonSolver and jacobianNnz typed",
          st.get("newtonSolver") in ("dense", "sparse")
          and isinstance(st.get("jacobianNnz"), int),
          str({k: st.get(k) for k in ("newtonSolver", "jacobianNnz")}))
    tables = docA.get("tables", {})
    check("A: tables keys are exactly nodes and pipes",
          list(tables.keys()) == ["nodes", "pipes"], str(list(tables.keys())))
    check_table("A nodes", tables["nodes"],
                ["name", "p", "pressureFixed", "externalRate"])
    check_table("A pipes", tables["pipes"],
                ["name", "from", "to", "q", "v", "re", "f", "dp", "holdup",
                 "regime", "temperature"])
    pn = parse_nodes(outA)
    nodesA = by_name(tables["nodes"]["rows"])
    check("A: node p equals the printed node line",
          set(nodesA) == set(pn) and all(near(nodesA[n]["p"], pn[n]) for n in pn),
          str({n: (nodesA[n]["p"], pn[n]) for n in pn}))
    check("A: node pressureFixed and externalRate",
          nodesA["A"]["pressureFixed"] is True and nodesA["B"]["pressureFixed"] is True
          and nodesA["A"]["externalRate"] == 0 and nodesA["B"]["externalRate"] == 0)
    pp = parse_pipes(outA)
    pipesA = by_name(tables["pipes"]["rows"])
    check("A: pipe row equals the printed pipe line (q v re f dp)",
          "P" in pipesA and pipesA["P"]["from"] == "A" and pipesA["P"]["to"] == "B"
          and near(pipesA["P"]["q"], pp["P"]["Q"])
          and near(pipesA["P"]["v"], pp["P"]["v"])
          and near(pipesA["P"]["re"], pp["P"]["Re"])
          and near(pipesA["P"]["f"], pp["P"]["f"])
          and near(pipesA["P"]["dp"], pp["P"]["dp"]),
          str(pipesA.get("P")))
    check("A: single-phase holdup 0 and regime -1",
          pipesA["P"]["holdup"] == 0 and pipesA["P"]["regime"] == -1)
    units = {c["key"]: c["unit"] for c in tables["pipes"]["columns"]}
    units.update({c["key"]: c["unit"] for c in tables["nodes"]["columns"]})
    check("A: SI units are declared on the dimensioned columns",
          units.get("p") == "Pa" and units.get("externalRate") == "m3/s"
          and units.get("q") == "m3/s" and units.get("v") == "m/s"
          and units.get("dp") == "Pa" and units.get("temperature") == "K",
          str(units))

    # D (gating) on this deck
    plain = DECK_A.replace("output { json __JSON__; }\n", "")
    rcP, outP, _d = run_text(plain, "plain")
    shutil.rmtree(_d, ignore_errors=True)
    check("D: output block leaves stdout byte-identical",
          rcP == rcA and outP == outA)
    pathA2 = os.path.join(dA, "result2.json")
    rcA2, _, _d = run_text(DECK_A.replace("__JSON__", pathA2), "min2")
    shutil.rmtree(_d, ignore_errors=True)
    check("D: two runs write byte-identical JSON",
          rcA2 == 0 and open(pathA, "rb").read() == open(pathA2, "rb").read())
    rcNo, outNo, dn = run_text(plain, "nojson")
    check("D: absent block writes no json file",
          rcNo == 0 and not any(f.endswith(".json") for f in os.listdir(dn)),
          str(os.listdir(dn)))
    shutil.rmtree(dn, ignore_errors=True)
    badDeck = DECK_A.replace("__JSON__", "/nonexistent-chflow-dir-xyz/out.json")
    rcBad, outBad, _d = run_text(badDeck, "badpath")
    shutil.rmtree(_d, ignore_errors=True)
    check("D: unopenable json path is refused loud",
          rcBad != 0 and "1d result json: cannot open" in outBad,
          outBad.strip().splitlines()[-1][:120] if outBad.strip() else "")
finally:
    shutil.rmtree(dA, ignore_errors=True)

# ===========================================================================
# B. conservation case + compatibilityReport: tracers, conservation, compat
# ===========================================================================
main_src = open(os.path.join(CASES, "steadyConservationReport", "case.dict"),
                encoding="utf-8").read()
dB = tempfile.mkdtemp()
try:
    pathB = os.path.join(dB, "b.json")
    srcB = main_src.replace(
        "conservationReport { enable true; }",
        "conservationReport { enable true; }\ncompatibilityReport { enable true; }\n"
        "output { json %s; }" % pathB, 1)
    check("B: main deck carries the output block", srcB != main_src)
    rcB, outB, _d = run_text(srcB, "main")
    shutil.rmtree(_d, ignore_errors=True)
    check("B: conservation deck converged", rcB == 0 and "converged" in outB)
    docB, _ = load_json_strict(pathB)
    check("B: sections are tables/tracers/conservation/compatibility (no thermal)",
          list(docB.keys()) == ["kind", "version", "meta", "status", "tables",
                                "tracers", "conservation", "compatibility"],
          str(list(docB.keys())))
    check("B: meta mode steady fluid constant-fluid 4 nodes 3 pipes",
          docB["meta"].get("mode") == "steady"
          and docB["meta"].get("fluid") == "constant-fluid"
          and docB["meta"].get("nodes") == 4 and docB["meta"].get("pipes") == 3)
    nodesB = by_name(docB["tables"]["nodes"]["rows"])
    check("B: fixed node Outlet true, others false; declared sources equal externalRate",
          nodesB["Outlet"]["pressureFixed"] is True
          and nodesB["W1"]["pressureFixed"] is False
          and near(nodesB["W1"]["externalRate"], 0.002, 1e-15)
          and near(nodesB["W2"]["externalRate"], 0.001, 1e-15)
          and nodesB["M"]["externalRate"] == 0)
    # tracers
    tr = docB["tracers"]
    check("B: tracer names T1 T2 and transport ledger equals printed line",
          tr.get("names") == ["T1", "T2"]
          and tr.get("sweeps") == int(parse_tracer_transport(outB)["sweeps"])
          and tr.get("converged") is True)
    check_table("B tracer nodes", tr["nodes"],
                ["name", "tracer:T1", "tracer:T2"])
    check_table("B tracer pipes", tr["pipes"],
                ["name", "tracer:T1", "tracer:T2"])
    ntm = parse_tracer_map(outB, "nodeTracer")
    ptm = parse_tracer_map(outB, "pipeTracer")
    tn = by_name(tr["nodes"]["rows"])
    tp = by_name(tr["pipes"]["rows"])
    ok_tr = True
    for slot in ("T1", "T2"):
        for nm, want in ntm[slot].items():
            got = tn[nm]["tracer:" + slot]
            ok_tr = ok_tr and (got is None if want is None else near(got, want, 1e-12, 1e-15))
        for nm, want in ptm[slot].items():
            ok_tr = ok_tr and near(tp[nm]["tracer:" + slot], want, 1e-12, 1e-15)
    check("B: tracer values equal printed nodeTracer/pipeTracer (boundary null)", ok_tr)
    check("B: boundary node Outlet tracer is null",
          tn["Outlet"]["tracer:T1"] is None and tn["Outlet"]["tracer:T2"] is None)
    # conservation
    chead, crows = parse_conservation(outB)
    cons = docB["conservation"]
    check("B: conservation header equals printed conservation report line",
          cons.get("nodes") == int(chead["nodes"]) and cons.get("pipes") == int(chead["pipes"])
          and cons.get("boundaryNodes") == int(chead["boundaryNodes"])
          and cons.get("species") == int(chead["species"])
          and cons.get("energy") is (chead["energy"] == "yes"), str(chead))
    check("B: conservation row count equals the printed rows",
          len(cons["rows"]) == len(crows), f"{len(cons['rows'])} vs {len(crows)}")
    ok_c = len(cons["rows"]) == len(crows)
    for j, (cr, jr) in enumerate(zip(cons["rows"], crows)):
        keys = ("law", "name", "inflow", "outflow", "source", "residual", "relative")
        ok_c = ok_c and set(cr.keys()) == set(keys)
        ok_c = ok_c and cr["law"] == jr["law"] and cr["name"] == jr["name"]
        for k in ("inflow", "outflow", "source", "residual", "relative"):
            ok_c = ok_c and near(cr[k], jr[k], 1e-14, 1e-18)
    check("B: conservation rows equal printed conservation lines", ok_c)
    # compatibility
    cmode, crow = parse_compat_features(outB)
    comp = docB["compatibility"]
    check("B: compatibility mode and 10 rows equal printed rows",
          comp.get("mode") == cmode and len(comp.get("rows", [])) == len(crow) == 10
          and all(r["feature"] == w["feature"] and r["declared"] == w["declared"]
                  and r["cell"] == w["cell"] and (r["reason"] or None) == w["reason"]
                  for r, w in zip(comp["rows"], crow)),
          f"mode={comp.get('mode')} rows={len(comp.get('rows', []))}")
finally:
    shutil.rmtree(dB, ignore_errors=True)

# ===========================================================================
# C. black-oil thermal case + all blocks: thermal section + energy row
# ===========================================================================
bo_src = open(os.path.join(CASES, "steadyThermalCoupledBo", "case.dict"),
              encoding="utf-8").read()
dC = tempfile.mkdtemp()
try:
    pathC = os.path.join(dC, "c.json")
    extra = ("conservationReport { enable true; }\n"
             "compatibilityReport { enable true; }\n"
             "output { json %s; }\n" % pathC)
    srcC = bo_src.replace("solve {", extra + "solve {", 1)
    check("C: thermal deck carries the output block", srcC != bo_src)
    rcC, outC, _d = run_text(srcC, "bo")
    shutil.rmtree(_d, ignore_errors=True)
    check("C: black-oil thermal deck converged", rcC == 0 and "converged" in outC)
    docC, _ = load_json_strict(pathC)
    check("C: sections are tables/thermal/conservation/compatibility (no tracers)",
          list(docC.keys()) == ["kind", "version", "meta", "status", "tables",
                                "thermal", "conservation", "compatibility"],
          str(list(docC.keys())))
    check("C: meta mode thermal-picard fluid black-oil",
          docC["meta"].get("mode") == "thermal-picard"
          and docC["meta"].get("fluid") == "black-oil")
    th = docC["thermal"]
    tc = parse_thermal_coupling(outC)
    check("C: thermal ledger equals printed thermalCoupling line",
          th.get("mode") == tc["mode"] and th.get("sweeps") == int(tc["sweeps"])
          and th.get("converged") is (tc["converged"] == "yes")
          and th.get("dpMoved") is (tc["dpMoved"] == "yes")
          and near(th.get("maxMoveK"), float(tc["maxMove"]), 1e-11, 1e-14)
          and near(th.get("referenceHeatCapacity"), float(tc["referenceCp"]), 1e-12, 0),
          f"{ {k: th.get(k) for k in ('mode', 'sweeps', 'converged', 'dpMoved')} } vs {tc}")
    check_table("C thermal nodes", th["nodes"], ["name", "t", "origin"])
    check_table("C thermal pipes", th["pipes"],
                ["name", "tin", "tout", "mdot", "cp"])
    tnc = parse_thermal_nodes(outC)
    tec = parse_thermal_ends(outC)
    thn = by_name(th["nodes"]["rows"])
    thp = by_name(th["pipes"]["rows"])
    check("C: thermal node T and origin equal printed thermalNode lines",
          all(near(thn[n]["t"], v[0], 1e-11, 1e-12) and thn[n]["origin"] == v[1]
              for n, v in tnc.items()))
    check("C: thermal pipe tin/tout/mdot/cp equal printed thermalEnd lines",
          all(near(thp[p]["tin"], v["Tin"]) and near(thp[p]["tout"], v["Tout"])
              and near(thp[p]["mdot"], v["mdot"]) and near(thp[p]["cp"], v["cp"])
              for p, v in tec.items()))
    consC = docC["conservation"]
    check("C: conservation has energy row (energy true, 2 rows: mass + energy)",
          consC.get("energy") is True and len(consC.get("rows", [])) == 2
          and consC["rows"][0]["law"] == "mass"
          and consC["rows"][1]["law"] == "energy",
          str([r["law"] for r in consC.get("rows", [])]))
    _, crowsC = parse_conservation(outC)
    check("C: energy row values equal the printed conservation energy line",
          len(crowsC) == 2
          and all(near(consC["rows"][j][k], crowsC[j][k], 1e-14, 1e-18)
                  for j in range(2)
                  for k in ("inflow", "outflow", "source", "residual", "relative")))
    cmodeC, crowC = parse_compat_features(outC)
    check("C: compatibility mode thermal-picard with black-oil declared",
          docC["compatibility"].get("mode") == "thermal-picard" == cmodeC
          and [r["feature"] for r in docC["compatibility"]["rows"] if r["declared"]]
          == ["black-oil"]
          and len(docC["compatibility"]["rows"]) == 10)
finally:
    shutil.rmtree(dC, ignore_errors=True)

# ===========================================================================
# E. composition tracking case: composition section equals printed rows
# ===========================================================================
def parse_composition(out):
    ledger = None
    pipes = {}
    nodes = {}
    for t in tok_lines(out):
        if t[0] == "compositionTracking":
            ledger = {}
            i = 1
            while i + 1 < len(t):
                if t[i] == "names":
                    break
                ledger[t[i]] = t[i + 1]
                i += 2
        elif t[0] == "compositionRow" and len(t) > 2:
            rec = {"mole": []}
            i = 2
            while i < len(t):
                if t[i] == "mole":
                    rec["mole"] = [float(x) for x in t[i + 1:]]
                    break
                rec[t[i]] = t[i + 1]
                i += 2
            pipes[t[1]] = rec
        elif t[0] == "compositionNode" and len(t) > 2:
            rec = {"mole": []}
            i = 2
            while i < len(t):
                if t[i] == "mole":
                    rec["mole"] = [float(x) for x in t[i + 1:]]
                    break
                rec[t[i]] = t[i + 1]
                i += 2
            nodes[t[1]] = rec
    return ledger, pipes, nodes


comp_src = open(os.path.join(CASES, "networkCompositionTracking", "case.dict"),
                encoding="utf-8").read()
dE = tempfile.mkdtemp()
try:
    pathE = os.path.join(dE, "e.json")
    srcE = comp_src.replace("solve {", "output { json %s; }\nsolve {" % pathE, 1)
    check("E: composition deck carries the output block", srcE != comp_src)
    rcE, outE, _d = run_text(srcE, "comp")
    shutil.rmtree(_d, ignore_errors=True)
    check("E: composition deck converged", rcE == 0 and "converged" in outE)
    docE, _ = load_json_strict(pathE)
    check("E: sections are tables/composition only (no thermal/tracers/cons/compat)",
          list(docE.keys()) == ["kind", "version", "meta", "status", "tables",
                                "composition"],
          str(list(docE.keys())))
    led, cpipes, cnodes = parse_composition(outE)
    comp = docE["composition"]
    comps = ["methane", "ethane", "propane"]
    check("E: component names and ledger equal the printed compositionTracking line",
          comp.get("componentNames") == comps
          and comp.get("passes") == int(led["passes"])
          and comp.get("converged") is (led["converged"] == "yes")
          and comp.get("repriced") is (led["repriced"] == "yes")
          and near(comp.get("maxMove"), float(led["maxMove"]), 1e-12, 1e-18),
          f"{ {k: comp.get(k) for k in ('passes', 'converged', 'repriced')} } vs {led}")
    check_table("E composition pipes", comp["pipes"],
                ["name", "up", "q", "rhoIn", "M", "nDot", "pvt"]
                + ["mole:" + c for c in comps])
    check_table("E composition nodes", comp["nodes"],
                ["name", "feed"] + ["mole:" + c for c in comps])
    cp = by_name(comp["pipes"]["rows"])
    cn = by_name(comp["nodes"]["rows"])
    ok_e = True
    for name, want in cpipes.items():
        got = cp[name]
        ok_e = ok_e and got["up"] == want["up"]
        ok_e = ok_e and near(got["q"], float(want["q"]))
        ok_e = ok_e and near(got["rhoIn"], float(want["rhoIn"]))
        ok_e = ok_e and near(got["M"], float(want["M"]))
        ok_e = ok_e and near(got["nDot"], float(want["nDot"]))
        ok_e = ok_e and got["pvt"] == want["pvt"]
        ok_e = ok_e and all(near(got["mole:" + c], x, 1e-12, 1e-15)
                            for c, x in zip(comps, want["mole"]))
    check("E: composition pipe rows equal the printed compositionRow lines", ok_e)
    ok_en = True
    for name, want in cnodes.items():
        got = cn[name]
        ok_en = ok_en and got["feed"] is (want["feed"] == "yes")
        ok_en = ok_en and all(near(got["mole:" + c], x, 1e-12, 1e-15)
                              for c, x in zip(comps, want["mole"]))
    check("E: composition node rows equal the printed compositionNode lines", ok_en)
finally:
    shutil.rmtree(dE, ignore_errors=True)

print(f"\n{accepted} accepted criteria")
if fails:
    print("FAILED:", ", ".join(fails))
    sys.exit(1)
print("ALL PASS")
