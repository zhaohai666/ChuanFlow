#!/usr/bin/env python3
"""5.462 (L1) -- the monolithic steady thermal-hydraulic Newton, audited on the
certified legal sub-domain (rows with no wall relaxation, no Joule-Thomson, no HX).

The claim under audit is that pressure and temperature unknowns are solved in ONE
augmented dense linear system per Newton step, with NO inner whole-network pressure
Newton, and that the analytic augmented block the kernel steps on matches its own
finite-difference reference at the round-off floor. This file re-derives what it can
from the report instead of repeating printed numbers:

  1. The fixed point. The monolithic run, the undeclared default (Picard) run and the
     finite-difference implicit run all land on the same temperature field.

  2. The augmented block. The checker rebuilds the energy mixing rule from the
     reported per-pipe mass rates and heat capacities, forms its own temperature
     Jacobian, and builds its own central-difference Jacobian of that residual; the
     kernel's internal full augmented FD audit (pressure + temperature, every element)
     is reported as auditMaxAbsDiff / auditEntries, and the checker pins both to the
     floor. The hydraulic block J_pp is the shared single-pass law reused verbatim; it
     is checked for self-consistency against that helper (ppSelfDiff), and its central-
     difference dispersion is reported separately (ppFdProbe) rather than billed to the
     thermal chain.

  3. The cost ledger. The monolithic step spends one dense augmented solve and ZERO
     nested pressure Newtons; the two-layer 5.426/5.461 structure spends a whole
     network pressure Newton per outer step and per FD matrix column.

  4. Domain (§5.727 / SEPTH). The analytic domain stays the single-phase table
     domain; black oil, live flash, separator rows and EOS Joule-Thomson rows are
     accepted on the measured cross-block path and must land on the default Picard
     field. Refused out loud here: an unknown key/mode word, a constant-property
     line (no march to couple), a pure-JT row and an over-cooling HX row. The wall
     and controlled-HX rows are accepted (5.685) and match the default field.

usage: check_thermal_monolithic.py [exe] [case.dict]
"""
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
DEFAULT_EXE = "/Users/haizai/project/ChuanFlow/build/src/1d/apps/chflow-1d-steady"
DEFAULT_CASE = os.path.join(HERE, "cases", "thermalMonolithic", "case.dict")

EXE = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else DEFAULT_EXE
CASE = os.path.abspath(sys.argv[2]) if len(sys.argv) > 2 else DEFAULT_CASE
CASE_DIR = os.path.dirname(CASE)
TEXT = open(CASE).read()

fails = []
accept_count = 0
refuse_count = 0


def check(name, cond, detail=""):
    global accept_count
    print(f"{'ok:  ' if cond else 'FAIL:'} {name} {detail}")
    if cond:
        accept_count += 1
    else:
        fails.append(name)


def rel(a, b):
    return abs(a - b) / max(abs(a), abs(b), 1e-300)


def run(text):
    d = tempfile.mkdtemp()
    try:
        path = os.path.join(d, "case.dict")
        open(path, "w").write(text)
        p = subprocess.run([EXE, path], capture_output=True, text=True, cwd=d)
        return p.returncode, p.stdout + p.stderr
    finally:
        shutil.rmtree(d)


# ------------------------------------------------------------------ deck parse
def strip_comments(text):
    return "\n".join(re.sub(r"//.*", "", ln) for ln in text.splitlines())


def top_blocks(body):
    res = []
    i, n = 0, len(body)
    while i < n:
        m = re.match(r"\s*(\w+)\s*\{", body[i:])
        if not m:
            i += 1
            continue
        name = m.group(1)
        j = i + m.end()
        depth = 1
        while j < n and depth > 0:
            if body[j] == "{":
                depth += 1
            elif body[j] == "}":
                depth -= 1
            j += 1
        res.append((name, body[i + m.end():j - 1]))
        i = j
    return res


def scalar(bl, key):
    m = re.search(key + r"\s+([0-9.eE+-]+)", bl)
    return float(m.group(1)) if m else None


def word(bl, key):
    m = re.search(key + r"\s+(\w+)", bl)
    return m.group(1) if m else None


def num_list(bl, key):
    m = re.search(key + r"\s*\(([^)]*)\)", bl)
    return [float(x) for x in m.group(1).split()] if m else []


def parse_deck(text):
    t = strip_comments(text)
    deck = {"nodes": {}, "pipes": {}, "pvt": {}, "referenceCp": None,
            "newtonTol": None}
    fm = re.search(r"\bfluid\s*\{", t)
    if fm:
        depth, j = 0, fm.end() - 1
        while j < len(t):
            if t[j] == "{":
                depth += 1
            elif t[j] == "}":
                depth -= 1
                if depth == 0:
                    break
            j += 1
        fbody = t[fm.end():j]
        pvt = next((inner for nm, inner in top_blocks(fbody) if nm == "pvt"), None)
        if pvt is not None:
            deck["pvt"]["pressure"] = num_list(pvt, "pressure")
            deck["pvt"]["rho"] = num_list(pvt, "rho")
    nm = re.search(r"\bnodes\s*\{", t)
    if nm:
        depth, j = 0, nm.end() - 1
        while j < len(t):
            if t[j] == "{":
                depth += 1
            elif t[j] == "}":
                depth -= 1
                if depth == 0:
                    break
            j += 1
        for name, bl in top_blocks(t[nm.end():j]):
            deck["nodes"][name] = {"p": scalar(bl, "pressure"),
                                   "T": scalar(bl, "temperature")}
    pm = re.search(r"\bpipes\s*\{", t)
    if pm:
        depth, j = 0, pm.end() - 1
        while j < len(t):
            if t[j] == "{":
                depth += 1
            elif t[j] == "}":
                depth -= 1
                if depth == 0:
                    break
            j += 1
        for name, bl in top_blocks(t[pm.end():j]):
            deck["pipes"][name] = {
                "up": re.search(r"from\s+(\w+)", bl).group(1),
                "dn": re.search(r"to\s+(\w+)", bl).group(1),
                "length": scalar(bl, "length"),
                "u": scalar(bl, "wallHeatTransfer"),
                "segU": num_list(bl, "wallHeatTransferSegments"),
                "jt": word(bl, "jouleThomson"),
                "hx": "heatExchanger" in bl,
            }
    tm = re.search(r"\bthermalCoupling\s*\{", t)
    if tm:
        depth, j = 0, tm.end() - 1
        while j < len(t):
            if t[j] == "{":
                depth += 1
            elif t[j] == "}":
                depth -= 1
                if depth == 0:
                    break
            j += 1
        tbl = t[tm.end():j]
        deck["referenceCp"] = scalar(tbl, "referenceHeatCapacity")
        deck["newtonTol"] = scalar(tbl, "newtonTol")
    return deck


# ----------------------------------------------------------------- output parse
def mono_ledger(out):
    m = re.search(
        r"monolithic unknowns p (\d+) T (\d+) hydraulicEvaluations (\d+) "
        r"denseLinearSolves (\d+) nestedPressureNewtons (\d+) ptProbeMax (\S+) "
        r"auditEntries (\d+) auditMaxAbsDiff (\S+) auditMaxAbsFd (\S+) "
        r"ppSelfDiff (\S+) ppFdProbe (\S+) elapsedMs (\S+)",
        out)
    if not m:
        return None
    return {"p": int(m.group(1)), "T": int(m.group(2)),
            "evals": int(m.group(3)), "dense": int(m.group(4)),
            "nested": int(m.group(5)), "ptProbe": float(m.group(6)),
            "entries": int(m.group(7)), "auditDiff": float(m.group(8)),
            "auditFd": float(m.group(9)), "ppSelf": float(m.group(10)),
            "ppProbe": float(m.group(11)), "elapsed": float(m.group(12))}


def coupling(out):
    m = re.search(r"thermalCoupling sweeps (\d+) maxMove (\S+) tolerance (\S+) "
                  r"relax (\S+) converged (\w+) dpMoved (\w+) referenceCp (\S+) "
                  r"mode (\S+) outer (\d+)", out)
    if not m:
        return None
    return {"sweeps": int(m.group(1)), "maxMove": float(m.group(2)),
            "converged": m.group(5) == "yes", "dpMoved": m.group(6) == "yes",
            "mode": m.group(8), "outer": int(m.group(9))}


def nodesT(out):
    return {m.group(1): float(m.group(2))
            for m in re.finditer(r"thermalNode (\w+) T ([0-9.eE+-]+)", out)}


def ends(out):
    r = {}
    for m in re.finditer(
            r"thermalEnd (\w+) Tin ([0-9.eE+-]+) Tout ([0-9.eE+-]+) "
            r"mdot ([0-9.eE+-]+) cp ([0-9.eE+-]+)", out):
        r[m.group(1)] = {"Tin": float(m.group(2)), "Tout": float(m.group(3)),
                         "mdot": float(m.group(4)), "cp": float(m.group(5))}
    return r


# ------------------------------------------------------- density from the table
def make_rho(deck):
    p = deck["pvt"].get("pressure")
    r = deck["pvt"].get("rho")
    if not p or not r:
        return None

    def rho(pres):
        if pres <= p[0]:
            return r[0]
        if pres >= p[-1]:
            return r[-1]
        for k in range(len(p) - 1):
            if p[k] <= pres <= p[k + 1]:
                t = (pres - p[k]) / (p[k + 1] - p[k])
                return r[k] + (r[k + 1] - r[k]) * t
        return r[-1]

    return rho


def build_residual(deck, END):
    """Python energy mixing rule on the reported mass rates."""
    free = [n for n, v in deck["nodes"].items() if v["T"] is None]
    idx = {n: k for k, n in enumerate(free)}
    datum = {n: v["T"] for n, v in deck["nodes"].items() if v["T"] is not None}
    wgt = {n: 0.0 for n in free}
    for name, p in deck["pipes"].items():
        e = END[name]
        wgt[p["dn"]] += e["mdot"] * e["cp"]

    def residual(T):
        s = [0.0] * len(free)
        for name, p in deck["pipes"].items():
            e = END[name]
            if p["dn"] not in idx:
                continue
            if p["up"] in datum:
                Tout = datum[p["up"]]
            else:
                Tout = T[idx[p["up"]]]
            s[idx[p["dn"]]] += e["mdot"] * e["cp"] * Tout
        for j, n in enumerate(free):
            s[j] = s[j] / wgt[n] - T[j]
        return s

    return free, idx, wgt, datum, residual


def fd_jacobian(free, residual, T0):
    m = len(free)
    Jf = [[0.0] * m for _ in range(m)]
    for u in range(m):
        dT = 1e-3 * max(1.0, abs(T0[u]))
        Tp = list(T0)
        Tm = list(T0)
        Tp[u] += dT
        Tm[u] -= dT
        sp = residual(Tp)
        sm = residual(Tm)
        for v in range(m):
            Jf[v][u] = (sp[v] - sm[v]) / (2.0 * dT)
    return Jf


def max_abs(a, b=None):
    if b is None:
        return max(abs(x) for row in a for x in row)
    return max(abs(a[v][u] - b[v][u]) for v in range(len(a))
               for u in range(len(a[0])))


# ================================================================ 1. monolithic
deck = parse_deck(TEXT)
FREE = [n for n, v in deck["nodes"].items() if v["T"] is None]

rc, out_m = run(TEXT)
cou_m = coupling(out_m)
led_m = mono_ledger(out_m)
check("monolithic deck runs", led_m is not None, f"rc={rc}")
check("monolithic converges",
      cou_m is not None and cou_m["converged"],
      f"maxMove={cou_m['maxMove'] if cou_m else None}")
check("pressure field does not read the temperature field (table fluid)",
      cou_m is not None and not cou_m["dpMoved"], "")
check("monolithic ledger: one outer Newton step",
      cou_m is not None and cou_m["outer"] == 1,
      f"outer={cou_m['outer'] if cou_m else None}")
check("monolithic ledger: one augmented dense solve",
      led_m is not None and led_m["dense"] == 1,
      f"dense={led_m['dense'] if led_m else None}")
check("monolithic ledger: zero nested pressure Newtons",
      led_m is not None and led_m["nested"] == 0,
      f"nested={led_m['nested'] if led_m else None}")
check("monolithic ledger: J_pt probe at zero (T does not move the hydraulics)",
      led_m is not None and led_m["ptProbe"] == 0.0,
      f"ptProbe={led_m['ptProbe'] if led_m else None}")
check("monolithic ledger: 15 single-pass evaluations stand in for the inner Newton",
      led_m is not None and led_m["evals"] == 15,
      f"evals={led_m['evals'] if led_m else None}")
check("monolithic ledger: entries = (p+T)^2 augmented block",
      led_m is not None and led_m["entries"] == (led_m["p"] + led_m["T"]) ** 2,
      f"entries={led_m['entries'] if led_m else None}")

# own residual on the reported converged field
END = ends(out_m)
NT = nodesT(out_m)
free, idx, wgt, datum, residual = build_residual(deck, END)
T0 = [NT[n] for n in free]
own_s = residual(T0)
check("own energy residual settles at the reported fixed point",
      max(abs(x) for x in own_s) <= 1e-9,
      f"max|s|={max(abs(x) for x in own_s):.3e}")

Jfd = fd_jacobian(free, residual, T0)
# own analytic T block: identity rows; a free->free pipe carries slope 1 on this bare
# sub-domain, so J[dn][up] = mdot cp / wgt[dn], diagonal -1.
m = len(free)
Jown = [[-1.0 if v == u else 0.0 for u in range(m)] for v in range(m)]
for name, p in deck["pipes"].items():
    e = END[name]
    if p["up"] in idx and p["dn"] in idx:
        Jown[idx[p["dn"]]][idx[p["up"]]] += e["mdot"] * e["cp"] / wgt[p["dn"]]
own_diff = max_abs(Jown, Jfd)
check("own analytic T block agrees with own finite-difference Jacobian",
      own_diff <= 2e-9, f"max|J_a - J_fd|={own_diff:.3e}")

# the kernel's internal full augmented FD audit covers the pressure cross block too.
check("kernel augmented audit at the round-off floor",
      led_m is not None and led_m["auditDiff"] <= 2e-9 * max(1.0, led_m["auditFd"]),
      f"auditDiff={led_m['auditDiff']:.3e} tol={2e-9 * max(1.0, led_m['auditFd']):.3e}")
check("hydraulic block is self-consistent with the shared helper",
      led_m is not None and led_m["ppSelf"] == 0.0,
      f"ppSelf={led_m['ppSelf']!r}")
print(f"      (pp central-difference probe dispersion: "
      f"{led_m['ppProbe']:.3e}, reported not gated)")

# identity bare row: T(S2) == T(J2) exactly, as on the 5.400 bare line
check("row E: identity, T(S2) == T(J2)", NT["S2"] == NT["J2"],
      f"{NT['S2']!r} vs {NT['J2']!r}")

# --- same fixed point: undeclared default (Picard) and fd implicit runs
TEXT_DEF = TEXT.replace("    mode monolithic;\n", "")
rc, out_def = run(TEXT_DEF)
cou_def = coupling(out_def)
check("default (Picard) deck runs and converges",
      cou_def is not None and cou_def["converged"], f"rc={rc}")
check("monolithic and default land on the same temperature field",
      all(abs(NT[n] - nodesT(out_def)[n]) < 1e-9 for n in NT),
      " / ".join(f"{n}:{NT[n]:.3e}/{nodesT(out_def).get(n):.3e}" for n in NT))

TEXT_FD = TEXT.replace("    mode monolithic;\n", "    mode implicit;\n    jacobian fd;\n")
rc, out_fd = run(TEXT_FD)
cou_fd = coupling(out_fd)
check("fd implicit deck runs and converges",
      cou_fd is not None and cou_fd["converged"], f"rc={rc}")
check("monolithic and fd land on the same temperature field",
      all(abs(NT[n] - nodesT(out_fd)[n]) < 1e-9 for n in NT),
      " / ".join(f"{n}:{NT[n]:.3e}/{nodesT(out_fd).get(n):.3e}" for n in NT))

# byte-identical twin: the undeclared default prints no monolithic ledger row
check("undeclared default prints no monolithic ledger row",
      "monolithic unknowns" not in out_def and "thermalRow" not in out_def, "")

# ================================================================ 2. refusals
def refuse(label, text, needle):
    global refuse_count
    rc, out = run(text)
    ok = rc != 0 and needle in out
    print(f"{'ok:  ' if ok else 'FAIL:'} refused: {label} "
          f"{'(rc=%d)' % rc if not ok else ''}")
    if ok:
        refuse_count += 1
    else:
        fails.append(f"refused: {label}")


# 1. unknown thermalCoupling key
refuse("unknown key modex",
       TEXT.replace("mode monolithic;", "modex monolithic;"),
       "thermalCoupling key 'modex' is not one of")

# 2. unknown mode word
refuse("unknown mode word 'dense'",
       TEXT.replace("mode monolithic;", "mode dense;"),
       "mode must be picard, implicit or monolithic")

# 3. black-oil network: §5.727 (SEPTH) opens the extended domain on the measured
#    cross-block path; the monolithic step must accept the deck and land on the
#    same field the default Picard run does (check_thermal_coupled_domain.py
#    audits the ledger and the fixed-point agreement end to end).
bo_path = os.path.join(CASE_DIR, "..", "steadyThermalCoupledBo", "case.dict")
if os.path.exists(bo_path):
    BO = open(bo_path).read()
    bo_mono = BO.replace("thermalCoupling\n{",
                         "thermalCoupling\n{\n    mode monolithic;\n"
                         "    newtonMaxIter 40;\n    newtonTol 1e-10;\n"
                         "    tolerance 1e-10;")
    rc, out_bm = run(bo_mono)
    cbm = coupling(out_bm)
    check("black-oil network accepted by monolithic (measured cross blocks)",
          cbm is not None and cbm["converged"]
          and "monolithicJacobian measured" in out_bm, f"rc={rc}")
    rc, out_bp = run(BO)
    cbp = coupling(out_bp)
    check("black-oil monolithic matches the default Picard field",
          cbp is not None and cbp["converged"] and all(
              abs(nodesT(out_bm)[n] - nodesT(out_bp).get(n, 1e9)) < 1e-6
              for n in nodesT(out_bm)),
          " / ".join(f"{n}:{nodesT(out_bm)[n]:.6e}/{nodesT(out_bp).get(n):.6e}"
                     for n in nodesT(out_bm)))

# 4. constant-property line (no pvt fluid)
REF_CONST = """fluid { rho 850; mu 0.1; }
thermalCoupling
{
    mode monolithic;
    referenceHeatCapacity 2100;
    newtonTol 1e-10;
}
nodes { S { pressure 2.0e6; temperature 360; } T { pressure 1.0e6; } }
pipes { L { from S; to T; length 400; diameter 0.05; } }
solve { maxIter 100; tol 1e-11; }
"""
refuse("monolithic with no pvt fluid", REF_CONST, "monolithic with no pvt fluid")

# 5. live-flash fluid: accepted on the measured path (§5.727). The single-line
#    deck keeps this audit cheap; the full coupled live-flash fixed point
#    (free pressure unknown, dpMoved yes, J_pt nonzero) is audited in
#    check_thermal_coupled_domain.py.
REF_LIVE = """fluid
{
    pvt
    {
        pressure ( 0.5e6 1.0e6 2.0e6 3.0e6 );
        temperature 330.0;
        compositional
        {
            composition { methane 0.95; ethane 0.05; }
            temperature 330.0;
            liveFlash true;
        }
    }
}
thermalCoupling
{
    mode monolithic;
    tolerance 1e-8;
    referenceHeatCapacity 2100;
    newtonTol 1e-9;
    newtonMaxIter 12;
}
nodes { S { pressure 2.0e6; temperature 360.0; } T { pressure 1.0e6; } }
pipes { L { from S; to T; length 400; diameter 0.05; heatCapacity 2200;
            wallHeatTransfer 3; wallTemperature 270; jouleThomson 5.0e-7;
            temperatureFeedback true; } }
solve { maxIter 100; tol 1e-11; }
"""
rc, out_lm = run(REF_LIVE)
clm = coupling(out_lm)
check("live-flash fluid accepted by monolithic (measured cross blocks)",
      clm is not None and clm["converged"]
      and "monolithicJacobian measured" in out_lm, f"rc={rc}")
rc, out_lp = run(REF_LIVE.replace("    mode monolithic;\n", ""))
clp = coupling(out_lp)
check("live-flash monolithic matches the default Picard field",
      clp is not None and clp["converged"] and all(
          abs(nodesT(out_lm)[n] - nodesT(out_lp).get(n, 1e9)) < 1e-6
          for n in nodesT(out_lm)),
      " / ".join(f"{n}:{nodesT(out_lm)[n]:.6e}/{nodesT(out_lp).get(n):.6e}"
                 for n in nodesT(out_lm)))

# 6. EOS-derived Joule-Thomson row: accepted on the measured path (§5.727).
REF_EOS = """fluid
{
    pvt
    {
        pressure ( 0.5e6 1.0e6 2.0e6 3.0e6 4.0e6 );
        temperature 330.0;
        compositional
        {
            composition { methane 0.95; ethane 0.05; }
            temperature 330.0;
            liveFlash false;
        }
    }
}
thermalCoupling
{
    mode monolithic;
    referenceHeatCapacity 2100;
    newtonTol 1e-10;
}
nodes { S { pressure 2.0e6; temperature 360; } T { pressure 1.0e6; } }
pipes { L { from S; to T; length 400; diameter 0.05; heatCapacity 2200; jouleThomson eos; } }
solve { maxIter 100; tol 1e-11; }
"""
rc, out_em = run(REF_EOS)
cem = coupling(out_em)
check("EOS joule-thomson row accepted by monolithic (measured cross blocks)",
      cem is not None and cem["converged"]
      and "monolithicJacobian measured" in out_em, f"rc={rc}")
rc, out_ep = run(REF_EOS.replace("    mode monolithic;\n", ""))
cep = coupling(out_ep)
check("EOS-JT monolithic matches the default Picard field",
      cep is not None and cep["converged"] and all(
          abs(nodesT(out_em)[n] - nodesT(out_ep).get(n, 1e9)) < 1e-6
          for n in nodesT(out_em)),
      " / ".join(f"{n}:{nodesT(out_em)[n]:.6e}/{nodesT(out_ep).get(n):.6e}"
                 for n in nodesT(out_em)))

# 7. wall-relaxation row: 5.685 closes the pressure->temperature channel with
#    the deterministic march implicit derivative (pOut(q,pUp)); the monolithic
#    step is accepted and must land on the same field as the default Picard run.
REF_WALL = TEXT.replace(
    "from J1; to J2;",
    "from J1; to J2;\n        wallHeatTransfer 5; wallTemperature 280; heatCapacity 2200;")
rc, out_w = run(REF_WALL)
cw = coupling(out_w)
lw = mono_ledger(out_w)
check("wall-relaxation row accepted by monolithic", lw is not None and cw is not None
      and cw["converged"], f"rc={rc}")
if lw is not None:
    check("wall row audit within the bracket-noise floor",
          lw["auditDiff"] <= 5e-7 * max(1.0, lw["auditFd"]),
          f"auditDiff={lw['auditDiff']:.3e}")
    rc2, out_wd = run(REF_WALL.replace("    mode monolithic;\n", ""))
    cwd = coupling(out_wd)
    check("wall row monolithic matches default temperature field",
          cwd is not None and cwd["converged"] and all(
              abs(nodesT(out_w)[n] - nodesT(out_wd).get(n, 1e9)) < 1e-7
              for n in nodesT(out_w)),
          " / ".join(f"{n}:{nodesT(out_w)[n]:.3e}/{nodesT(out_wd).get(n):.3e}"
                     for n in nodesT(out_w)))

# 8. pure constant Joule-Thomson row: the parser refuses a row that books a cp /
#    wall key without a wall exchange (the JT-only march reads none of them).
REF_JT = TEXT.replace(
    "from J1; to J2;",
    "from J1; to J2;\n        heatCapacity 2200; jouleThomson 6.0e-7;")
refuse("pure JT row (parser refusal)", REF_JT,
       "a pure Joule-Thomson march reads none of them")

# 9. controlled heat exchanger row: a physical duty is accepted by 5.685 (the
#    march implicit derivative carries d(1/m)/dp through the controlled duty);
#    a duty larger than the stream enthalpy (capacity -2e5) leaves a negative
#    absolute temperature and is refused by the walk replay guard.
REF_HX_OK = TEXT.replace(
    "from J2; to TK;",
    "from J2; to TK;\n        heatCapacity 2200;\n        heatExchanger { label cooler; "
    "type controlled; capacity -2.0e4; absPosition 500; }")
rc, out_h = run(REF_HX_OK)
ch = coupling(out_h)
lh = mono_ledger(out_h)
check("controlled HX row accepted by monolithic", lh is not None and ch is not None
      and ch["converged"], f"rc={rc}")
if lh is not None:
    check("controlled HX row audit within the bracket-noise floor",
          lh["auditDiff"] <= 5e-7 * max(1.0, lh["auditFd"]),
          f"auditDiff={lh['auditDiff']:.3e}")
    rc2, out_hd = run(REF_HX_OK.replace("    mode monolithic;\n", ""))
    chd = coupling(out_hd)
    check("controlled HX row monolithic matches default temperature field",
          chd is not None and chd["converged"] and all(
              abs(nodesT(out_h)[n] - nodesT(out_hd).get(n, 1e9)) < 1e-7
              for n in nodesT(out_h)),
          " / ".join(f"{n}:{nodesT(out_h)[n]:.3e}/{nodesT(out_hd).get(n):.3e}"
                     for n in nodesT(out_h)))
REF_HX = TEXT.replace(
    "from J2; to TK;",
    "from J2; to TK;\n        heatCapacity 2200;\n        heatExchanger { label cooler; "
    "type controlled; capacity -2.0e5; absPosition 500; }")
refuse("over-cooling HX row (non-positive absolute temperature)", REF_HX,
       "walk replay off by")

# ------------------------------------------------------------------- summary
print()
print(f"accepted criteria: {accept_count}; refusals pinned: {refuse_count}")
if fails:
    print(f"{len(fails)} criterion(s) failed")
    raise SystemExit(1)
print(f"all criteria passed ({len(deck['pipes'])} rows, {len(deck['nodes'])} nodes, "
      f"{len(free)} temperature unknowns / {led_m['p'] if led_m else '?'} pressure)")
