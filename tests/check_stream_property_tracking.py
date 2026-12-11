#!/usr/bin/env python3
"""5.79 / K2 -- a stream's composition travels with the stream, and it moves the hydraulics.

The claim under audit is not "the report prints a mixed GOR". It is that the mixed pair is
what the row was SOLVED with, which turns a bookkeeping feature into a physical one. So this
file does three things:

  1. It re-derives the junction field from the numbers the run reports. At every node it
     books (qo, qw, qg) from each arriving row's own reported pair and rate, sums them, and
     forms

         gor = sum(qg) / sum(qo),   waterCut = sum(qw) / (sum(qo) + sum(qw))

     which must reproduce the reported node value, and each row must then carry its
     upstream-in-flow node's pair. If the loop had been a readout bolted on after the solve,
     criterion 1 would fail while the printed columns still looked plausible.

  2. It pins the LAW, not just the number. The ratio-of-sums reading is compared against the
     tempting mean-of-arriving-ratios reading and demanded to be far from it, so a future
     refactor cannot quietly switch to the wrong one and keep the test green. On this case the
     two differ by 73% at J1, because gas rides on the OIL rate: weighting a ratio by a
     liquid rate silently assumes every stream has the same water cut.

  3. It checks that composition reaches the fluid and the fluid reaches the flow: the
     standard-state mass the row books (m / Q) must equal blackOilMassPerOilSm3() evaluated at
     the row's MIXED pair and not at the case's declared one - which is the accounting proof
     that the repricing is real, not cosmetic. Then, with the block deleted, every reported
     number is the old uniform-composition network.

Supporting criteria: liquid conservation at each junction as an identity (which also verifies
the units a `sources{}` rate is booked in, rather than trusting a comment), geometric
convergence of the fixed point, the same field reached from a different relaxation factor, a
single-source network reporting `repriced no` (a topology with nothing to mix must not claim
it moved), and the six refusals.

usage: check_stream_property_tracking.py <exe> <case.dict>
"""
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile

if len(sys.argv) != 3:
    raise SystemExit(__doc__)

EXE, CASE = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2])
TEXT = open(CASE).read()

MOL_AIR = 28.9647
RGAS = 8.314462618
PSTD, TSTD = 101325.0, 288.15

fails = []


def check(name, cond, detail=""):
    print(f"{'ok:  ' if cond else 'FAIL:'} {name} {detail}")
    if not cond:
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


def strip_comments(text):
    return "\n".join(re.sub(r"//.*", "", ln) for ln in text.splitlines())


# --------------------------------------------------------------- deck topology
def parse_deck(text):
    t = strip_comments(text)
    fl = re.search(r"blackoil\s*\{(.*?)\}", t, re.S).group(1)

    def num(key, blk=fl):
        m = re.search(key + r"\s+([0-9.eE+-]+)", blk)
        return float(m.group(1)) if m else None

    decl = {"gor": num("gor"), "wc": num("waterCut")}
    nodes = {}
    nb = re.search(r"\nnodes\s*\{", t)
    depth, end = 0, nb.end()
    i = end - 1
    while True:
        if t[i] == "{":
            depth += 1
        elif t[i] == "}":
            depth -= 1
            if depth == 0:
                break
        i += 1
    body = t[end:i]
    for m in re.finditer(r"(\w+)\s*\{([^{}]*)\}", body):
        nm, bl = m.group(1), m.group(2)
        nodes[nm] = {"p": num("pressure", bl), "gor": num("gor", bl),
                     "wc": num("waterCut", bl)}
    pipes = []
    pb = re.search(r"\npipes\s*\{", t)
    depth, i = 0, pb.end() - 1
    while True:
        if t[i] == "{":
            depth += 1
        elif t[i] == "}":
            depth -= 1
            if depth == 0:
                break
        i += 1
    for m in re.finditer(r"(\w+)\s*\{([^{}]*)\}", t[pb.end():i]):
        bl = m.group(2)
        pipes.append({"n": m.group(1),
                      "from": re.search(r"from\s+(\w+)", bl).group(1),
                      "to": re.search(r"to\s+(\w+)", bl).group(1)})
    src = {}
    ms = re.search(r"\nsources\s*\{(.*?)\n\}", t, re.S)
    if ms:
        for m in re.finditer(r"(\w+)\s*\{([^{}]*)\}", ms.group(1)):
            src[m.group(1)] = {"node": re.search(r"node\s+(\w+)", m.group(2)).group(1),
                               "rate": num("rate", m.group(2))}
    return decl, nodes, pipes, src


DECL, NODES, PIPES, SOURCES = parse_deck(TEXT)


def mass_per_sm3(gor, wc):
    """blackOilMassPerOilSm3(), re-derived from the case's fluid block."""
    rho_gas_std = PSTD * (DECL_GG * MOL_AIR / 1000.0) / (RGAS * TSTD)
    wor = wc / (1.0 - wc) if wc > 0 else 0.0
    return DECL_OIL + gor * rho_gas_std + wor * DECL_WD


_decl_body = strip_comments(TEXT)
_gb = re.search(r"blackoil\s*\{(.*?)\}", _decl_body, re.S).group(1)
DECL_GG = float(re.search(r"gasGravity\s+([0-9.eE+-]+)", _gb).group(1))
DECL_OIL = float(re.search(r"oilDensity\s+([0-9.eE+-]+)", _gb).group(1))
_wd = re.search(r"waterDensity\s+([0-9.eE+-]+)", _gb)
_wv = re.search(r"waterViscosity\s+([0-9.eE+-]+)", _gb)
DECL_WD = float(_wd.group(1)) if _wd else 1000.0
_ = _wv  # viscosity is not part of the mass accounting

# ------------------------------------------------------------------- the run
rc, out = run(TEXT)
check("the case runs", rc == 0, f"rc={rc} :: "
      + (out.strip().splitlines()[-1] if out.strip() else ""))
check("converged", " (converged)" in out, "")

head = re.search(r"streamTracking passes (\d+) maxMove (\S+) tolerance (\S+) converged "
                 r"(\w+) repriced (\w+) rows (\d+)", out)
check("the fixed point reports itself", head is not None, "")
passes = int(head.group(1))
check("and it converged inside its budget",
      head.group(4) == "yes" and passes >= 2, f"passes={passes}")
check("it repriced something", head.group(5) == "yes", "")
check("one row per pipe", int(head.group(6)) == len(PIPES), "")


def rows(out):
    r = {}
    for m in re.finditer(r"streamRow (\w+) gor (\S+) waterCut (\S+) q (\S+)", out):
        r[m.group(1)] = (float(m.group(2)), float(m.group(3)), float(m.group(4)))
    return r


def nodesf(out):
    r = {}
    for m in re.finditer(r"streamNode (\w+) gor (\S+) waterCut (\S+)", out):
        r[m.group(1)] = (float(m.group(2)), float(m.group(3)))
    return r


def pipesq(out):
    r = {}
    for m in re.finditer(r"pipe (\w+) Q (\S+) .*? m (\S+)", out):
        r[m.group(1)] = (float(m.group(2)), float(m.group(3)))
    return r


RW, NW, PQ = rows(out), nodesf(out), pipesq(out)
check("every row and every node published a pair",
      len(RW) == len(PIPES) and len(NW) == len(NODES), f"{len(RW)} / {len(NW)}")

# the Q a row carries is the same number the hydraulic report prints
for p in PIPES:
    check(f"{p['n']}: the tracked rate is the solved rate",
          rel(RW[p['n']][2], abs(PQ[p['n']][0])) < 1e-11,
          f"{RW[p['n']][2]!r} vs {PQ[p['n']][0]!r}")

# ---------------------------------------------- 1. the mixing law, re-derived
def direction(p):
    """Rows run from->to when the solved rate is positive (the transport's own rule)."""
    return (p["from"], p["to"], 1.0) if PQ[p["n"]][0] >= 0.0 else (p["to"], p["from"], -1.0)


worst_mix = 0.0
for nm in NODES:
    qo = qw = qg = 0.0
    fed = False
    for p in PIPES:
        up, dn, sg = direction(p)
        if dn != nm:
            continue
        g, w, q = RW[p["n"]]
        qo += q * (1.0 - w); qw += q * w; qg += q * (1.0 - w) * g
        fed = True
    for s in SOURCES.values():
        if s["node"] != nm:
            continue
        # exactly the C++ rule: a node datum wins, otherwise the case's declared pair
        g = NODES[nm]["gor"] if NODES[nm]["gor"] is not None else DECL["gor"]
        w = NODES[nm]["wc"] if NODES[nm]["wc"] is not None else DECL["wc"]
        qo += s["rate"] * (1.0 - w); qw += s["rate"] * w
        qg += s["rate"] * (1.0 - w) * g
        fed = True
    if not fed or nm not in NW:
        continue
    if NODES[nm]["gor"] is not None or NODES[nm]["wc"] is not None:
        continue  # a Dirichlet node: its datum IS the answer, and 3. below checks it
    got = NW[nm]
    if qo > 0.0:
        e_g = qg / qo
        liq = qo + qw
        e_w = qw / liq if liq > 0 else 0.0
        worst_mix = max(worst_mix, rel(got[0], e_g), rel(got[1], e_w))
        check(f"node {nm}: gor is the ratio of summed surface rates",
              rel(got[0], e_g) < 1e-11, f"{got[0]!r} vs {e_g!r}")
        check(f"node {nm}: water cut likewise", rel(got[1], e_w) < 1e-11,
              f"{got[1]!r} vs {e_w!r}")
check(f"the whole node field re-derives (worst {worst_mix:.2e})",
      worst_mix < 1e-11, "")

# ---------------------------------------------- 2. the law, not just the number
j1 = "J1"
arr = [(RW[p["n"]][0], RW[p["n"]][1], RW[p["n"]][2]) for p in PIPES
       if direction(p)[1] == j1]
tot = sum(a[2] for a in arr)
mean_of_ratios = sum(q * g for g, w, q in arr) / tot
sum_of_ratios = (sum(q * (1 - w) * g for g, w, q in arr)
                 / sum(q * (1 - w) for g, w, q in arr))
check("the reported pair is NOT the mean of arriving ratios",
      rel(NW[j1][0], mean_of_ratios) > 0.1,
      f"mean-of-ratios would be {mean_of_ratios!r}, reported {NW[j1][0]!r}")

# ------------------------------------- 3. each row draws its upstream node's pair
for p in PIPES:
    up, dn, _sg = direction(p)
    g, w, _q = RW[p["n"]]
    datum = NODES[up]
    if datum["gor"] is not None or datum["wc"] is not None:
        exp = (datum["gor"] if datum["gor"] is not None else NW.get(up, (DECL["gor"],))[0],
               datum["wc"] if datum["wc"] is not None else NW.get(up, (0, DECL["wc"]))[1])
        check(f"{p['n']}: draws its source node's Dirichlet datum",
              rel(g, exp[0]) < 1e-11, f"{g!r} vs {exp[0]!r}")
    else:
        check(f"{p['n']}: draws the mixed pair of the node it leaves from",
              rel(g, NW[up][0]) < 1e-11 and rel(w, NW[up][1]) < 1e-11,
              f"({g!r}, {w!r}) vs node {up} ({NW[up][0]!r}, {NW[up][1]!r})")

# ----------------------------------------------- 4. liquid conservation per junction
for nm in NODES:
    inn = sum(RW[p["n"]][2] for p in PIPES if direction(p)[1] == nm)
    outv = sum(RW[p["n"]][2] for p in PIPES if direction(p)[0] == nm)
    ext = sum(s["rate"] for s in SOURCES.values() if s["node"] == nm)
    if NODES[nm]["p"] is not None:
        continue  # a fixed-pressure node is a reservoir: it takes what the network gives
    check(f"node {nm}: liquid closes at the junction",
          rel(inn + ext, outv) < 1e-9, f"in {inn + ext!r} vs out {outv!r}")

# global closure: everything the sources and wells put in must leave at the sink
total_in = sum(RW[p["n"]][2] for p in PIPES if direction(p)[0] in NODES
               and NODES[direction(p)[0]]["p"] is not None)
total_out = sum(RW[p["n"]][2] for p in PIPES if direction(p)[1] in NODES
                and NODES[direction(p)[1]]["p"] is not None)
check("the network's total delivery equals what the fixed sources push in, plus injection",
      rel(total_in + sum(s["rate"] for s in SOURCES.values()), total_out) < 1e-9,
      f"in {total_in!r} + {sum(s['rate'] for s in SOURCES.values())!r} vs out {total_out!r}")

# -------------------- 5. the composition reached the FLUID, via the mass accounting
worst_mass = 0.0
for p in PIPES:
    g, w, _q = RW[p["n"]]
    Q, m = PQ[p["n"]]
    got = m / Q
    exp = mass_per_sm3(g, w)
    decl = mass_per_sm3(DECL["gor"], DECL["wc"])
    worst_mass = max(worst_mass, rel(got, exp))
    check(f"{p['n']}: m/Q is the mixed stream's stock-tank mass", rel(got, exp) < 1e-11,
          f"{got!r} vs mixed {exp!r} (declared {decl!r})")
check(f"and that differs from the declared pair (worst {worst_mass:.2e})",
      any(rel(mass_per_sm3(RW[p['n']][0], RW[p['n']][1]),
              mass_per_sm3(DECL["gor"], DECL["wc"])) > 1e-3 for p in PIPES),
      "composition never reached the accounting")

# ------------------------------------------------ 6. geometry and relaxation freedom
moves = [float(re.search(r"maxMove (\S+)", run(TEXT.replace(
    "tolerance 1e-12;", f"tolerance {t};"))[1]).group(1)) for t in ("1e-3", "1e-6", "1e-12")]
check("the fixed point contracts geometrically", moves[1] < moves[0] and moves[2] < moves[1],
      " -> ".join(f"{m:.3g}" for m in moves))
for relax in ("0.5", "0.8"):
    rc_r, out_r = run(TEXT.replace("streamTracking\n{",
                                   f"streamTracking\n{{\n    underRelaxation {relax};"))
    check(f"relax {relax} converges", rc_r == 0, f"rc={rc_r}")
    if rc_r == 0:
        RW2 = rows(out_r)
        worst_r = max(max(rel(RW[p["n"]][i], RW2[p["n"]][i]) for i in (0, 1))
                      for p in PIPES)
        check(f"relax {relax} reaches the SAME field", worst_r < 1e-9,
              f"worst {worst_r:.3e}")

# ------------------------------------------------------- 7. the off-state witnesses
rc_d, out_d = run(TEXT.replace("streamTracking\n{\n    maxPasses 40;\n"
                              "    tolerance 1e-12;\n}\n", ""))
check("deleted runs", rc_d == 0, f"rc={rc_d}")
check("and publishes no stream columns at all", "streamRow " not in out_d, "")
moved = [rel(PQ[p["n"]][0], float(re.search(r"pipe %s Q (\S+)" % p["n"], out_d).group(1)))
         for p in PIPES]
check("deleting it changes every row's rate", all(mv > 1e-6 for mv in moved),
      " / ".join(f"{mv:.2e}" for mv in moved))
# A topology with nothing to mix must not claim it moved. Note what "nothing to mix"
# actually requires: one inflow per node AND no datum anywhere AND no injection - because a
# source node's datum is itself a re-pricing, and an injected stream changes the ratio. That
# is the whole content of `repriced`, so this deck is the minimal honest witness.
SINGLE = """fluid
{
    blackoil { gasGravity 0.72; oilDensity 838; gor 120; waterCut 0.25;
               temperature 371.4; surfaceTension 0.025; }
}
nodes { S { pressure 2.0e6; } T { pressure 1.5e6; } }
pipes { L { from S; to T; length 1000; diameter 0.1; } }
streamTracking { maxPasses 10; tolerance 1e-12; }
solve { maxIter 200; tol 1e-11; }
"""
rc_s, out_s = run(SINGLE)
check("a mix-free network still runs", rc_s == 0, f"rc={rc_s}")
if rc_s == 0:
    hs = re.search(r"streamTracking passes \d+ maxMove \S+ tolerance \S+ converged "
                   r"(\w+) repriced (\w+)", out_s)
    check("and honestly reports repriced no", hs and hs.group(2) == "no",
          str(hs.group(0) if hs else None))
    rs = rows(out_s)
    check("with every row still priced at the declared pair",
          all(abs(v[0] - DECL["gor"]) < 1e-12 and abs(v[1] - DECL["wc"]) < 1e-12
              for v in rs.values()), str(rs))

# --------------------------------------------------------------- 8. the refusals
def refuse(label, text, needle):
    rc_r, out_r = run(text)
    check(f"refused: {label}", rc_r != 0 and needle in out_r,
          f"rc={rc_r} :: " + (out_r.strip().splitlines()[-1] if out_r.strip() else ""))


BASE = TEXT.replace("streamTracking\n{\n    maxPasses 40;\n    tolerance 1e-12;\n}\n", "")
refuse("maxPasses below 1",
       TEXT.replace("maxPasses 40;", "maxPasses 0;"), "maxPasses must be at least 1")
refuse("a non-positive tolerance",
       TEXT.replace("tolerance 1e-12;", "tolerance 0;"), "must be positive")
refuse("underRelaxation above 1",
       TEXT.replace("streamTracking\n{", "streamTracking\n{\n    underRelaxation 2;"),
       "underRelaxation outside (0, 1]")
refuse("waterCut out of range",
       BASE.replace("W1 { pressure 2.40e6; gor 45;  waterCut 0.06; }",
                    "W1 { pressure 2.40e6; gor 45;  waterCut 1.4; }")
       + "\nstreamTracking { maxPasses 4; }\n", "volume fraction")
refuse("a negative gor datum",
       BASE.replace("W1 { pressure 2.40e6; gor 45;  waterCut 0.06; }",
                    "W1 { pressure 2.40e6; gor -5;  waterCut 0.06; }")
       + "\nstreamTracking { maxPasses 4; }\n", "cannot be negative")
refuse("nesting inside thermalCoupling", TEXT + "\nthermalCoupling { maxSweeps 5; }\n",
       "composes with thermalCoupling")

print()
if fails:
    print(f"{len(fails)} criterion(s) failed")
    raise SystemExit(1)
print(f"all criteria passed ({len(PIPES)} rows, {len(NODES)} nodes, {passes} passes)")
