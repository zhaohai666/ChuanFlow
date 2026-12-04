#!/usr/bin/env python3
"""Batch-8: SENSITIVITY / MULTICASE workflow scheduling.

Both blocks are PURE app-layer schedulers: they clone the base network, apply
one override (sensitivity: the swept field at a value; multiCase: a case's
override set), re-run solveSteadyNetwork and report the declared responses.
Nothing in the kernel moved.

The checker verifies each report point against the SOLVER ITSELF (not a
re-implementation): for every swept value / every case it edits the same
override into the network blocks, strips the workflow block, re-runs the base
solve and reads the standing `node`/`pipe` readout. Judgements:
  * every sensitivity point response == the independent base solve (1e-9);
  * the response summary min/max/slope == the re-derived points;
  * sensitivity point 0 == the standing base solve (first value == declared);
  * every multiCase response == its independent base solve; the `base` case ==
    the standing solve; every delta == case - base;
  * byte-identity: stripping the block leaves the base readout unchanged;
  * a battery of loud refusals of the two grammars.

usage: check_steady_workflow.py <steady-exe> <sensitivity.dict> <multiCase.dict>
"""
import math
import os
import re
import subprocess
import sys
import tempfile

if len(sys.argv) < 4:
    raise SystemExit(__doc__)

STEADY = os.path.abspath(sys.argv[1])
SCASE = os.path.abspath(sys.argv[2])
MCASE = os.path.abspath(sys.argv[3])

fails = []


def check(name, cond, detail=""):
    print(f"{'ok:  ' if cond else 'FAIL:'} {name} {detail}")
    if not cond:
        fails.append(name)


def near(got, want, rtol=1e-9, atol=1e-9):
    return abs(got - want) <= rtol * abs(want) + atol


def run(body):
    with tempfile.TemporaryDirectory() as tmp:
        path = os.path.join(tmp, "t.dict")
        with open(path, "w") as fh:
            fh.write(body)
        p = subprocess.run([STEADY, path], capture_output=True, text=True, cwd=tmp)
    return p.returncode, p.stdout + p.stderr


def strip_block(text, key):
    m = re.search(r"\b" + re.escape(key) + r"\s*\{", text)
    if not m:
        raise SystemExit(f"no {key} block to strip")
    i = m.end() - 1
    depth = 0
    while i < len(text):
        if text[i] == "{":
            depth += 1
        elif text[i] == "}":
            depth -= 1
            if depth == 0:
                return text[:m.start()] + text[i + 1:]
        i += 1
    raise SystemExit(f"unterminated {key}")


def set_field(text, line_pat, field, val):
    m = re.search(line_pat, text)
    if not m:
        raise SystemExit(f"line for {field} not found ({line_pat})")
    line = m.group(0)
    new = re.sub(r"\b" + re.escape(field) + r"\s+[0-9.eE+-]+",
                 f"{field} {val}", line, count=1)
    return text[:m.start()] + new + text[m.end():]


def read_base(out):
    """node <n> p <val>; pipe <n> Q <val> ... dp <val>."""
    nodes, pipes = {}, {}
    for line in out.splitlines():
        t = line.replace("[chflow]", "").split()
        if not t:
            continue
        if t[0] == "node":
            nodes[t[1]] = float(t[3])
        elif t[0] == "pipe":
            name = t[1]
            d = {}
            for i in range(2, len(t) - 1):
                if t[i] == "Q":
                    d["flow"] = float(t[i + 1])
                elif t[i] == "dp":
                    d["dp"] = float(t[i + 1])
            pipes[name] = d
    return nodes, pipes


def resp_from_base(out, specs):
    nodes, pipes = read_base(out)
    vals = []
    for tgt, name, field in specs:
        if tgt == "node":
            vals.append(nodes[name])
        else:
            vals.append(pipes[name][field])
    return vals


# ---- the response specs (mirror the case files) ----
RESP = [("node", "M", "pressure"), ("pipe", "P1", "flow"), ("pipe", "P3", "dp")]

stext = re.sub(r"//[^\n]*", "", open(SCASE).read())
mtext = re.sub(r"//[^\n]*", "", open(MCASE).read())

# ============================ SENSITIVITY ============================
rc, out = run(stext)
check("sensitivity app ran", rc == 0)

hdr = re.search(r"sensitivity sweep (\w+) (\w+) (\w+) points (\d+)", out)
check("sensitivity header", hdr is not None and hdr.group(1) == "nodes"
      and hdr.group(2) == "W1" and hdr.group(3) == "pressure", str(hdr.groups() if hdr else None))

points = []
for m in re.finditer(r"sensitivity point (\d+) value ([-+0-9.eE]+) converged (\d)"
                     r" manifoldP ([-+0-9.eE]+) lineQ ([-+0-9.eE]+) flowDp ([-+0-9.eE]+)", out):
    points.append(dict(i=int(m.group(1)), v=float(m.group(2)),
                       conv=int(m.group(3)),
                       r=[float(m.group(k)) for k in (4, 5, 6)]))
check("three points echoed", len(points) == 3, str(len(points)))

summaries = {}
for m in re.finditer(r"sensitivity response (\w+) min ([-+0-9.eE]+) max ([-+0-9.eE]+)"
                     r" slope ([-+0-9.eE]+)", out):
    summaries[m.group(1)] = dict(mn=float(m.group(2)), mx=float(m.group(3)),
                                 slope=float(m.group(4)))
check("three responses summarized", len(summaries) == 3, str(list(summaries)))

labels = ["manifoldP", "lineQ", "flowDp"]
for p in points:
    base = strip_block(stext, "sensitivity")
    base = set_field(base, r"W1 \{[^}]*\}", "pressure", repr(p["v"]))
    rc2, out2 = run(base)
    check(f"sens point {p['i']} re-derivation ran", rc2 == 0)
    indep = resp_from_base(out2, RESP)
    for k in range(3):
        check(f"sens point {p['i']} {labels[k]} == independent solve",
              near(p["r"][k], indep[k]), f"{p['r'][k]!r} vs {indep[k]!r}")
    check(f"sens point {p['i']} converged", p["conv"] == 1)

# summary re-derived from the points
for k, lab in enumerate(labels):
    col = [p["r"][k] for p in points]
    vs = [p["v"] for p in points]
    s = summaries[lab]
    check(f"{lab} min", near(s["mn"], min(col)))
    check(f"{lab} max", near(s["mx"], max(col)))
    check(f"{lab} slope", near(s["slope"], (col[-1] - col[0]) / (vs[-1] - vs[0])))

# point 0 == standing base solve (first value == declared 2e6)
rc3, out3 = run(strip_block(stext, "sensitivity"))
stand = resp_from_base(out3, RESP)
check("sens point0 == standing base", all(near(points[0]["r"][k], stand[k]) for k in range(3)))

# monotone manifold pressure in W1 header
check("manifoldP increases with W1", points[2]["r"][0] > points[0]["r"][0])

# byte-identity: stripping the block leaves base readout unchanged
check("strip leaves no sensitivity lines", "sensitivity" not in out3)
check("base readout identical with/without block",
      [ln for ln in out.splitlines() if "sensitivity" not in ln] == out3.splitlines())

# refusals
def refuse(tag, body, needle):
    rcx, errx = run(body)
    check(tag, rcx != 0 and needle in errx, errx[-110:])

refuse("no sweep", strip_block(stext, "sensitivity") + "sensitivity { responses { a { target node; name M; field pressure; } } }",
       "needs a sweep")
refuse("scalar not list", stext.replace("pressure (2000000 2200000 2400000)", "pressure 2000000"),
       "must be a value list")
refuse("two lists", stext.replace(
    "sweep { nodes { W1 { pressure (2000000 2200000 2400000); } } }",
    "sweep { nodes { W1 { pressure (1 2); } W2 { pressure (3 4); } } }"),
    "exactly one field")
refuse("one value", stext.replace("(2000000 2200000 2400000)", "(2000000)"),
       "at least two values")
refuse("equal endpoints", stext.replace("(2000000 2200000 2400000)", "(2000000 2000000)"),
       "endpoints must differ")
refuse("unknown section", stext.replace("sweep { nodes", "sweep { trunks"),
       "unknown key")
refuse("unknown node field", stext.replace("W1 { pressure (", "W1 { velocity ("),
       "nodes field must be pressure")
refuse("negative diameter", stext.replace("nodes { W1 { pressure (2000000 2200000 2400000); } }",
       "pipes { P1 { diameter (-0.05 -0.06); } }"), "diameter > 0")
refuse("bad response target", stext.replace("target node; name M", "target trunk; name M"),
       "response target must be")
refuse("no responses", strip_block(stext, "responses"), "needs a responses")

# ============================ MULTICASE ============================
rc, out = run(mtext)
check("multiCase app ran", rc == 0)

ch = re.search(r"multiCase cases (\d+)", out)
check("multiCase header", ch is not None and int(ch.group(1)) == 4, str(ch.group(1) if ch else None))

cases = []
for m in re.finditer(r"multiCase case (\w+) converged (\d) manifoldP ([-+0-9.eE]+)"
                     r" lineQ ([-+0-9.eE]+) flowDp ([-+0-9.eE]+)", out):
    cases.append(dict(name=m.group(1), conv=int(m.group(2)),
                      r=[float(m.group(k)) for k in (3, 4, 5)]))
check("four cases echoed", len(cases) == 4, str([c["name"] for c in cases]))

deltas = {}
for m in re.finditer(r"multiCase delta (\w+) manifoldP ([-+0-9.eE]+) lineQ ([-+0-9.eE]+)"
                     r" flowDp ([-+0-9.eE]+)", out):
    deltas[m.group(1)] = [float(m.group(k)) for k in (2, 3, 4)]

# per-case override maps (mirror the case file)
case_over = {
    "base": [],
    "hiW1": [("nodes", "W1", "pressure", "2400000", r"W1 \{[^}]*\}")],
    "bigP3": [("pipes", "P3", "diameter", "0.075", r"P3 \{[^}]*\}")],
    "heavy": [("fluid", "", "rho", "950", r"fluid \{[^}]*\}")],
}
basecase = None
for c in cases:
    body = strip_block(mtext, "multiCase")
    for sec, nm, fld, val, pat in case_over[c["name"]]:
        body = set_field(body, pat, fld, val)
    rc2, out2 = run(body)
    check(f"case {c['name']} re-derivation ran", rc2 == 0)
    indep = resp_from_base(out2, RESP)
    for k in range(3):
        check(f"case {c['name']} {labels[k]} == independent solve",
              near(c["r"][k], indep[k]), f"{c['r'][k]!r} vs {indep[k]!r}")
    if c["name"] == "base":
        basecase = c["r"]

# base case == standing solve (no override)
rc3, out3 = run(strip_block(mtext, "multiCase"))
stand = resp_from_base(out3, RESP)
check("multiCase base == standing base", all(near(basecase[k], stand[k]) for k in range(3)))

# deltas == case - base
for c in cases:
    if c["name"] == "base":
        continue
    d = deltas.get(c["name"])
    check(f"delta {c['name']} echoed", d is not None)
    if d:
        for k in range(3):
            check(f"delta {c['name']} {labels[k]}", near(d[k], c["r"][k] - basecase[k]))

# hiW1 case lifts the manifold above base
hi = next(c for c in cases if c["name"] == "hiW1")
check("hiW1 lifts manifold above base", hi["r"][0] > basecase[0])

# byte-identity
check("strip leaves no multiCase lines", "multiCase" not in out3)
check("multiCase base readout identical",
      [ln for ln in out.splitlines() if "multiCase" not in ln] == out3.splitlines())

# refusals
refuse("no cases", strip_block(mtext, "cases") + "multiCase { responses { a { target node; name M; field pressure; } } }",
       "needs a cases")
refuse("empty cases", mtext.replace(
    "cases {\n        base  {};\n        hiW1  { nodes { W1 { pressure 2400000; } }; };\n        bigP3 { pipes { P3 { diameter 0.075; } }; };\n        heavy { fluid { rho 950; }; };\n    }",
    "cases { };"),
    "declares no case")
refuse("non-scalar override", mtext.replace("W1 { pressure 2400000; }", "W1 { pressure (1 2); }"),
       "override must be a scalar")
refuse("unknown case section", mtext.replace("hiW1  { nodes", "hiW1  { trunks"),
       "unknown key")
refuse("unknown case key", mtext.replace("bigP3 { pipes { P3 { diameter 0.075; } }; };",
       "bigP3 { bogus { x 1; } };"), "unknown key")

print(f"\n{'PASS' if not fails else 'FAIL'}: {len(fails)} failed")
if fails:
    raise SystemExit("FAILED: " + ", ".join(fails))
