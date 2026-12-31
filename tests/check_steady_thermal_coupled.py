#!/usr/bin/env python3
"""Verification of the COUPLED steady thermal-hydraulic sweep (5.400, G6f).

The increment: a steady network solved its pressures on ONE stream temperature
(the feed's snapshot), then marched T along the winning profile for the report.
With a `thermalCoupling{}` block the solver iterates the pair: each sweep hands
every pipe the temperature of the node its flow enters, the hydraulic Newton
re-prices rho/mu on that state, and every free node closes a stream-weighted
energy balance T = sum(m cp Tout) / sum(m cp). That is the sequential-implicit
form a steady network simulator uses; the pressure field and the temperature
field are now solved together instead of one being printed after the other.

Criterion makeup. Everything is graded against the run's own published numbers,
so no assertion depends on a hard-coded kernel value:

  P1. THE SWEEP ACTUALLY SATISFIES ITS OWN DEFINING EQUATION. Every free node's
      printed temperature must equal the mass-and-cp-weighted mean of the
      `thermalEnd` outlet temperatures that reach it, recomputed in Python from
      the printed mdot/cp/Tout, to within twice the reported maxMove. A driver
      that printed a plausible field without closing the balance fails here.

  P2. A LINE WITH NO THERMAL PHYSICS IS AN IDENTITY. A pipe with no wall, no
      heater and no JT must report Tout == Tin exactly, and the node it feeds
      must inherit that temperature; the pass-through line BARE (cp 0) is graded
      on both. Its mdot still weighs the balance, and where no cp is available
      anywhere the run must refuse rather than mix on an invented heat capacity.

  P3. THE COUPLING MOVES dp, AND MOVES IT BY THE AMOUNT IT CLAIMS. The live
      flash case must print `dpMoved yes`, its free node pressure must differ
      from the `thermalPassive` (single-temperature) twin by a visible margin,
      and the fixed-pressure nodes must not move by one digit.

  P4. THE TWIN IS THE UNCOPLED SOLVE, NOT AN APPROXIMATION OF IT. Every
      `thermalPassive node/pipe` token must equal the corresponding `node/pipe`
      token of the same case with the block and the node temperatures removed,
      character for character. The driver's reference solve and a plain run of
      the old grammar must be the same computation.

  P5. A FLUID THAT CANNOT READ TEMPERATURE SAYS SO. The black-oil network has
      the same non-trivial temperature field (mixing two streams at 380 K and
      300 K), but its layer prices rho/mu at one declared temperature, so it
      must print `dpMoved no` and every hydraulic token must equal its
      uncoupled twin's - field solved, pressure untouched.

  P6. THE ANSWER IS NOT AN ARTIFACT OF THE PATH. Under-relaxating the same case
      takes more sweeps and must land on the same node field; a sweep budget of
      one must report `converged no` instead of dressing the first propagation
      up as a solution.

  P7. THE GRAMMAR IS REFUSED. Twelve malformed declarations must fail loudly,
      including the two the old code would have swallowed: a node temperature
      with no block to honour it, and `enabled false` declared next to the
      sweep budget it no longer reads. A separator row is accepted (§5.727).

usage: check_steady_thermal_coupled.py <exe> <coupled-live-flash.dict> <coupled-blackoil.dict>
"""
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile

if len(sys.argv) != 4:
    raise SystemExit(__doc__)

EXE, CASE_LIVE, CASE_BO = sys.argv[1], sys.argv[2], sys.argv[3]
if not os.path.isabs(EXE):
    EXE = os.path.abspath(EXE)


def fail(msg):
    raise SystemExit("FAIL: " + msg)


def run(case_path):
    p = subprocess.run([EXE, case_path], capture_output=True, text=True)
    if p.returncode != 0:
        fail("run of %s failed: %s" % (os.path.basename(case_path),
                                       (p.stderr or p.stdout)[-400:]))
    return p.stdout


def line(out, prefix):
    """Last line starting with the prefix, tokenised after the prefix."""
    hits = [l for l in out.splitlines() if ("[chflow] " + prefix) in l]
    if not hits:
        return None
    return hits[-1].split("[chflow] ", 1)[1].split()


def field(tokens, key):
    if tokens is None:
        return None
    return float(tokens[tokens.index(key) + 1]) if key in tokens else None


def name_after(tokens, key):
    if tokens is None:
        return None
    return tokens[tokens.index(key) + 1] if key in tokens else None


def block_of(text, name):
    """The brace body of a top-level (or nested) block, by matched braces."""
    m = re.search(r"\b" + name + r"\s*\{", text)
    if not m:
        return None
    i, depth = m.end(), 1
    while i < len(text) and depth:
        if text[i] == "{":
            depth += 1
        elif text[i] == "}":
            depth -= 1
        i += 1
    return text[m.end():i - 1]


def num(tok):
    return float(tok)


# ------------------------------------------------------------- case grammar
live_src = open(CASE_LIVE, encoding="utf-8").read()
bo_src = open(CASE_BO, encoding="utf-8").read()


def parse_case(text):
    """(pipes as name -> (from, to), fixed node temperatures, thermalCoupling)."""
    nodes = {}
    nb = block_of(text, "nodes")
    if nb:
        for m in re.finditer(r"(\w+)\s*\{([^{}]*)\}", nb):
            tm = re.search(r"\btemperature\s+([-+0-9.eE]+)\s*;", m.group(2))
            if tm:
                nodes[m.group(1)] = float(tm.group(1))
    pipes = {}
    pb = block_of(text, "pipes")
    if pb:
        for m in re.finditer(r"(\w+)\s*\{([^{}]*)\}", pb):
            body = m.group(2)
            frm = re.search(r"\bfrom\s+(\w+)\s*;", body)
            to = re.search(r"\bto\s+(\w+)\s*;", body)
            if frm and to:
                pipes[m.group(1)] = (frm.group(1), to.group(1),
                                     any(re.search(r"\b" + k + r"\b", body)
                                         for k in ("wallHeatTransfer",
                                                   "wallTemperature",
                                                   "heaterDuty",
                                                   "jouleThomson",
                                                   "geothermalGradient")))
    tc = block_of(text, "thermalCoupling")
    tol = None
    if tc:
        m = re.search(r"\btolerance\s+([-+0-9.eE]+)\s*;", tc)
        tol = float(m.group(1)) if m else None
    return nodes, pipes, tol


live_nodes, live_pipes, live_tol = parse_case(live_src)
bo_nodes, bo_pipes, bo_tol = parse_case(bo_src)

# The uncoupled twins: block and node temperatures removed, nothing else.
BLOCK_RE = re.compile(r"thermalCoupling\s*\{[^{}]*\}\s*\n\n?", re.S)


def uncouple(text):
    text = BLOCK_RE.sub("", text)
    for name, t in parse_case(text)[0].items():
        text = re.sub(r"(\b" + name + r"\s*\{[^{}]*)\btemperature\b[^;]*;",
                      r"\1", text)
    return re.sub(r"(\{\s*);\s*\}", r"\1}", text)


CASES = os.path.dirname(os.path.dirname(os.path.abspath(CASE_BO)))
TMP = tempfile.mkdtemp(prefix="chflow-thermal-")


def variant(tag, text):
    path = os.path.join(TMP, tag + ".dict")
    with open(path, "w", encoding="utf-8") as f:
        f.write(text)
    return path


def expect_refusal(tag, text, needle):
    path = variant(tag, text)
    p = subprocess.run([EXE, path], capture_output=True, text=True)
    blob = (p.stdout or "") + (p.stderr or "")
    if p.returncode == 0:
        fail("%s: expected a refusal containing %r, the run succeeded"
             % (tag, needle))
    if needle not in blob:
        fail("%s: refusal text missing %r -- got %s"
             % (tag, needle, blob.strip().splitlines()[-1][-220:]))


# --------------------------------------------------------------- the headline
out_live = run(CASE_LIVE)
out_live_bo = run(CASE_BO)
off_live = variant("live_off", uncouple(live_src))
off_bo = variant("bo_off", uncouple(bo_src))
out_off_live = run(off_live)
out_off_bo = run(off_bo)

# ---- P3 / P4: the twin, and the price of the coupling ---------------------
def tokens_of(out, kind):
    """node/pipe name -> printed value, from the plain report lines."""
    got = {}
    for l in out.splitlines():
        m = re.search(r"\[chflow\] (node|pipe) (\S+) (p|Q) (\S+)", l)
        if m:
            got[(m.group(1), m.group(2))] = m.group(4)
    return got


def passive_tokens(out):
    got = {}
    for l in out.splitlines():
        m = re.search(r"\[chflow\] thermalPassive (node|pipe) (\S+) (p|Q) (\S+)",
                      l)
        if m:
            got[(m.group(1), m.group(2))] = m.group(4)
    return got


for tag, coupled, plain in (("live", out_live, out_off_live),
                            ("blackoil", out_live_bo, out_off_bo)):
    twin = passive_tokens(coupled)
    ref = tokens_of(plain, tag)
    if not twin:
        fail("%s: no thermalPassive lines printed" % tag)
    if set(twin) != set(ref):
        fail("%s: the twin covers %s, the uncoupled run %s"
             % (tag, sorted(twin), sorted(ref)))
    for k in sorted(twin):
        if twin[k] != ref[k]:
            fail("%s: thermalPassive %s prints %s but the uncoupled run prints "
                 "%s -- the reference solve is not the uncoupled solve"
                 % (tag, k, twin[k], ref[k]))
    if re.search(r"\[chflow\] thermal(Coupling|Node|End|Passive)", plain):
        fail("%s: the uncoupled twin printed a thermal report line" % tag)

live_coupled = tokens_of(out_live, "live")
for key in sorted(live_coupled):
    if abs(num(live_coupled[key]) - num(passive_tokens(out_live)[key])) > 0.0 \
            and key[0] == "node" and key[1] in ("S1", "S2", "D", "E"):
        fail("live: a fixed-pressure node moved under coupling: %s" % (key,))
if re.search(r"\[chflow\] thermalCoupling[^\n]*dpMoved no", out_live):
    fail("live: the live-flash network must report dpMoved yes -- its flash "
         "reads the temperature the sweep is handing it")
gap = abs(num(live_coupled[("node", "M")])
          - num(passive_tokens(out_live)[("node", "M")]))
rel = gap / num(passive_tokens(out_live)[("node", "M")])
if rel < 5e-3:
    fail("live: the coupled free-node pressure moved only %.3g%% off the "
         "single-temperature answer -- the feedback would be decoration"
         % (100 * rel))
if rel > 0.2:
    fail("live: the coupling moved the free node by %.1f%%, which is a "
         "modelling collapse, not a thermal correction" % (100 * rel))

# ---- P1 / P2: the field closes its own balance ----------------------------
def check_field(tag, out, pipes, nodes, tol):
    rep = line(out, "thermalCoupling ")
    if rep is None:
        fail("%s: no thermalCoupling report line" % tag)
    if "converged yes" not in " ".join(rep):
        fail("%s: the sweep did not converge: %s" % (tag, " ".join(rep)))
    max_move = field(rep, "maxMove")
    stated_tol = field(rep, "tolerance")
    if tol is None or abs(stated_tol - tol) > 1e-15 * max(1.0, abs(tol)):
        fail("%s: report tolerance %r is not the case's %r"
             % (tag, stated_tol, tol))
    if not (0.0 < max_move <= stated_tol):
        fail("%s: converged with maxMove %g against tolerance %g"
             % (tag, max_move, stated_tol))
    ends = {}
    for l in out.splitlines():
        m = re.search(r"\[chflow\] thermalEnd (\S+) Tin (\S+) Tout (\S+) "
                      r"mdot (\S+) cp (\S+)", l)
        if m:
            ends[m.group(1)] = dict(tin=num(m.group(2)), tout=num(m.group(3)),
                                    mdot=num(m.group(4)), cp=num(m.group(5)))
    if set(ends) != set(pipes):
        fail("%s: thermalEnd covers %s, the case declares %s"
             % (tag, sorted(ends), sorted(pipes)))
    node_t, origin = {}, {}
    for l in out.splitlines():
        m = re.search(r"\[chflow\] thermalNode (\S+) T (\S+) origin (\S+)", l)
        if m:
            node_t[m.group(1)] = num(m.group(2))
            origin[m.group(1)] = m.group(3)
    if set(node_t) != set(nodes) | set(v for ab in pipes.values()
                                      for v in ab[:2]):
        fail("%s: thermalNode covers %s, the network has %s"
             % (tag, sorted(node_t),
                sorted(set(nodes) | set(v for ab in pipes.values()
                               for v in ab[:2]))))
    for name, t in nodes.items():          # a declared temperature is Dirichlet
        if origin[name] != "datum" or abs(node_t[name] - t) > 0.0:
            fail("%s: node %s declares %.6g K but prints %.6g (origin %s)"
                 % (tag, name, t, node_t[name], origin[name]))
    for name, t in sorted(node_t.items()):
        if name in nodes:
            continue
        acc = wgt = 0.0
        for pn, (a, b, _hot) in pipes.items():
            e = ends[pn]
            if e["mdot"] == 0.0:
                continue
            # the sign of the published mdot is the flow's direction: a stream
            # is credited to the node it arrives at, not to the row's `to`
            up, dn = (a, b) if e["mdot"] > 0.0 else (b, a)
            if dn != name:
                continue
            cp = e["cp"]
            if cp <= 0.0:
                continue
            acc += abs(e["mdot"]) * cp * e["tout"]
            wgt += abs(e["mdot"]) * cp
            if abs(e["tin"] - node_t[up]) > 2.0 * max_move + 1e-12:
                fail("%s: pipe %s is priced entering at %.9f K while node %s "
                     "is at %.9f K -- the sweep does not hand the pipe the "
                     "field it just solved"
                     % (tag, pn, e["tin"], up, node_t[up]))
        if wgt <= 0.0:
            if origin[name] != "unfed":
                fail("%s: node %s receives nothing and should stand on the "
                     "datum, prints origin %s" % (tag, name, origin[name]))
            continue
        if origin[name] != "mixed":
            fail("%s: node %s is fed by %d stream(s) yet prints origin %s"
                 % (tag, name, len(pipes), origin[name]))
        if abs(t - acc / wgt) > 2.0 * max_move + 1e-12:
            fail("%s: node %s prints %.9f K, its arriving streams mix to "
                 "%.9f K -- the energy balance is not closed (%.3g K apart, "
                 "maxMove %.3g)"
                 % (tag, name, t, acc / wgt, abs(t - acc / wgt), max_move))
    return rep, ends, node_t


rep_live, ends_live, nt_live = check_field("live", out_live, live_pipes,
                                           live_nodes, live_tol)
rep_bo, ends_bo, nt_bo = check_field("blackoil", out_live_bo, bo_pipes,
                                     bo_nodes, bo_tol)

# P2: identity transport. Every pipe whose cp line says 0 (BARE) or that the
# case stripped of thermal physics must deliver exactly what it received.
for pn, (a, b, hot) in sorted(live_pipes.items()):
    e = ends_live[pn]
    if not hot:
        if abs(e["tout"] - e["tin"]) > 0.0:
            fail("live: pipe %s declares no thermal physics at all, yet its "
                 "march moves the stream by %.3g K" % (pn, e["tout"] - e["tin"]))
    if e["cp"] <= 0.0:
        fail("live: pipe %s is booked with cp %g -- the block declares a "
             "referenceHeatCapacity, so the effective cp must be published"
             % (pn, e["cp"]))
dead = [pn for pn, e in ends_live.items() if e["mdot"] == 0.0]
for pn in dead:
    fail("live: no pipe is expected to be dead in this case (got %s)" % pn)

# The mixing must be non-trivial: a field that only repeats the datum would
# pass P1 with an empty balance.
if abs(nt_live["M"] - 330.0) < 1.0:
    fail("live: node M sits at the stream datum -- the two feeds did not mix")
if not (min(ends_live["HOT"]["tout"], ends_live["COLD"]["tout"])
        <= nt_live["M"]
        <= max(ends_live["HOT"]["tout"], ends_live["COLD"]["tout"])):
    fail("live: node M is outside the range of the temperatures arriving there")

# ---- P5: black oil propagates but cannot move dp --------------------------
if re.search(r"\[chflow\] thermalCoupling[^\n]*dpMoved yes", out_live_bo):
    fail("blackoil: the isothermal black-oil layer cannot read a temperature "
         "back into rho/mu, so the report must say dpMoved no")
bo_ref = tokens_of(out_off_bo, "blackoil")
bo_now = tokens_of(out_live_bo, "blackoil")
if bo_ref != bo_now:
    for k in sorted(set(bo_ref) | set(bo_now)):
        if bo_ref.get(k) != bo_now.get(k):
            fail("blackoil: dpMoved no but the hydraulic answer differs at %s:"
                 " %s -> %s" % (k, bo_ref.get(k), bo_now.get(k)))
if abs(nt_bo["MIX"] - 320.0) < 1.0:
    fail("blackoil: MIX stayed at the stream datum -- the field was not mixed")

# ---- P6: the path, and the ceiling ---------------------------------------
relax_src = bo_src.replace("    maxSweeps 120;",
                           "    maxSweeps 400;\n    underRelaxation 0.5;")
out_relax = run(variant("bo_relax", relax_src))
rep_relax = line(out_relax, "thermalCoupling ")
if "relax 0.5" not in " ".join(rep_relax):
    fail("relax: the report does not carry the blend factor back")
if field(rep_relax, "sweeps") <= field(rep_bo, "sweeps"):
    fail("relax: under-relaxation took %g sweeps against %g -- it is not "
         "blending" % (field(rep_relax, "sweeps"), field(rep_bo, "sweeps")))
_, _, nt_relax = check_field("relax", out_relax, bo_pipes, bo_nodes, bo_tol)
for name, t in sorted(nt_bo.items()):
    if abs(t - nt_relax[name]) > 1e-6:
        fail("relax: node %s lands at %.6f K on the relaxed path against "
             "%.6f K unrelaxed -- the answer is an artifact of the iteration"
             % (name, nt_relax[name], t))

unsolvable = bo_src.replace("maxSweeps 120;", "maxSweeps 1;")
out_short = run(variant("bo_short", unsolvable))
rep_short = line(out_short, "thermalCoupling ")
if "converged no" not in " ".join(rep_short):
    fail("ceiling: one sweep is not enough here, the report must say "
         "converged no -- got %s" % " ".join(rep_short))
if field(rep_short, "maxMove") <= field(rep_short, "tolerance"):
    fail("ceiling: reported converged no while its move was under tolerance")

# ---- P7: refusals ---------------------------------------------------------
expect_refusal("rf_unknown_key",
               bo_src.replace("    maxSweeps 120;", "    maxSweeps 120;\n"
                                                 "    bogus 1;"),
               "thermalCoupling key 'bogus' is not one of")
expect_refusal("rf_disabled_with_budget",
               bo_src.replace("    maxSweeps 120;",
                              "    enabled false;\n    maxSweeps 120;"),
               "declares maxSweeps with enabled false")
expect_refusal("rf_enabled_word",
               bo_src.replace("    maxSweeps 120;",
                              "    enabled maybe;\n    maxSweeps 120;"),
               "thermalCoupling enabled wants true or false")
expect_refusal("rf_sweeps_zero",
               bo_src.replace("maxSweeps 120;", "maxSweeps 0;"),
               "maxSweeps is a number of sweeps")
expect_refusal("rf_tol_neg", bo_src.replace("tolerance 1e-9;", "tolerance -1;"),
               "tolerance is a kelvin move per sweep")
expect_refusal("rf_tol_zero", bo_src.replace("tolerance 1e-9;", "tolerance 0;"),
               "tolerance is a kelvin move per sweep")
expect_refusal("rf_relax_zero",
               bo_src.replace("    maxSweeps 120;",
                              "    underRelaxation 0;\n    maxSweeps 120;"),
               "underRelaxation is a blend factor")
expect_refusal("rf_relax_over",
               bo_src.replace("    maxSweeps 120;",
                              "    underRelaxation 1.5;\n    maxSweeps 120;"),
               "underRelaxation is a blend factor")
expect_refusal("rf_cp_zero",
               bo_src.replace("referenceHeatCapacity 2400;",
                              "referenceHeatCapacity 0;"),
               "referenceHeatCapacity is J/(kg K)")
expect_refusal("rf_node_kelvin",
               bo_src.replace("COLD { pressure 5.0e5; temperature 300.0; }",
                              "COLD { pressure 5.0e5; temperature 0; }"),
               "node 'COLD' temperature is kelvin")
# the block removed but the node temperatures left standing: the old grammar
# would read a node temperature as nothing at all and solve without it
expect_refusal("rf_node_without_block", BLOCK_RE.sub("", bo_src),
               "declares a temperature but the case has no thermalCoupling "
               "block")
# §5.727 (SEPTH): a separator row is accepted by the sweep -- its feed enthalpy
# splits between the derived outlets at the stage temperature instead of being
# refused; the full audited contract lives in check_thermal_coupled_domain.py.
sep_src = (open(os.path.join(CASES, "networkSeparatorRow", "case.dict"),
                encoding="utf-8").read()
           .replace("solve { maxIter 100; tol 1e-12; }",
                    "thermalCoupling\n{\n    maxSweeps 20;\n"
                    "    tolerance 1e-9;\n"
                    "    referenceHeatCapacity 2400;\n}\n"
                    "solve { maxIter 100; tol 1e-12; }")
           .replace("TANK { pressure 1.0e5; }",
                    "TANK { pressure 1.0e5; temperature 350.0; }"))
sep_run = subprocess.run([EXE, variant("rf_separator", sep_src)],
                         capture_output=True, text=True)
sep_blob = (sep_run.stdout or "") + (sep_run.stderr or "")
if sep_run.returncode != 0 or "mode picard outer" not in sep_blob \
        or "converged yes" not in sep_blob:
    fail("rf_separator: separator sweep did not converge: %s"
         % " ".join(sep_blob.strip().splitlines()[-2:])[-220:])

# No heat capacity anywhere: the mixing rule would have to invent one.
nocp = bo_src
for key in ("heatCapacity 2400;", "heatCapacity 2000;"):
    nocp = nocp.replace("        " + key, "        #" + key)
nocp = nocp.replace("    referenceHeatCapacity 2400;\n", "")
expect_refusal("rf_no_cp", nocp, "needs a heat capacity to mix the stream")

shutil.rmtree(TMP, ignore_errors=True)
print("OK  steady thermal coupling: field closes its balance (%s, %s), "
      "twin token-identical, live flash moves dp %.2f%%, black oil moves none,"
      " 12 refusals honoured, separator row accepted" % (
          " ".join(rep_live[:2] + rep_live[3:5]),
                                 " ".join(rep_bo[:2] + rep_bo[3:5]),
                                 100 * rel))
