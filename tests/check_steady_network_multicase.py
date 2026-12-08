#!/usr/bin/env python3
"""Section 11 batch-run surface: multiCase failure isolation + comparison table.

multiCase is a pure app-layer scheduler: it clones the base network, applies
each case's scalar overrides and re-runs solveSteadyNetwork. Nothing in the
kernel moved. The batch's core value is failure isolation -- a case that does
not converge (or whose solve throws) must not abort the cases after it.

Judgements (the same re-derivation discipline as check_steady_workflow.py --
every number is pinned against the SOLVER itself, never a re-implementation):
  * every converged case's responses == an independent base solve with the
    same override edited into the network blocks (1e-9);
  * the `base` case == the standing solve of the stripped network;
  * the failing case is marked NONCONVERGED, carries no response numbers, and
    its independent re-derivation also reports NOT converged (flag match);
  * the batch continues past the failed case (the case declared after it
    still solves and matches its independent re-derivation);
  * the cross-case table: columns echo the response labels, every row is
    bit-identical to its per-case line, the failed row shows NONCONVERGED,
    the summary counts cases / converged / nonconverged;
  * every delta == case - first converged case;
  * degenerate identity with sensitivity: a single-parameter, multi-value
    batch solved as multiCase cases is token-for-token identical to the same
    sweep solved as sensitivity (both schedule the same clone + solve);
  * byte-identity: stripping multiCase leaves the base readout unchanged;
  * refusals: duplicate case name, unknown override path (node / pipe), bad
    field, bad value range, non-scalar, unknown keys, empty batch.

usage: check_steady_network_multicase.py <steady-exe> <case.dict>
"""
import os
import re
import subprocess
import sys
import tempfile

if len(sys.argv) < 3:
    raise SystemExit(__doc__)

STEADY = os.path.abspath(sys.argv[1])
CASE = os.path.abspath(sys.argv[2])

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


# ---- mirrors of the case file ----
RESP = [("node", "M", "pressure"), ("pipe", "P1", "flow"), ("pipe", "P3", "dp")]
LABELS = ["manifoldP", "lineQ", "flowDp"]
CASE_OVER = {
    "base": [],
    "hiW1": [("W1 \\{[^}]*\\}", "pressure", "2400000")],
    "stuck": [("P3 \\{[^}]*\\}", "diameter", "0.0005")],
    "bigP2": [("P2 \\{[^}]*\\}", "diameter", "0.075")],
}

text = re.sub(r"//[^\n]*", "", open(CASE).read())

rc, out = run(text)
check("batch app ran (rc 0 despite the failed case)", rc == 0, f"rc={rc}")

ch = re.search(r"multiCase cases (\d+)", out)
check("header echoes 4 cases", ch is not None and int(ch.group(1)) == 4,
      str(ch.group(1) if ch else None))

# per-case lines: converged cases carry numbers, the failed one only a marker
cases, case_tokens = {}, {}
for m in re.finditer(r"multiCase case (\w+) converged 1 manifoldP ([-+0-9.eE]+)"
                     r" lineQ ([-+0-9.eE]+) flowDp ([-+0-9.eE]+)", out):
    cases[m.group(1)] = [float(m.group(k)) for k in (2, 3, 4)]
    case_tokens[m.group(1)] = [m.group(k) for k in (2, 3, 4)]
for m in re.finditer(r"multiCase case (\w+) NONCONVERGED", out):
    cases[m.group(1)] = None
    case_tokens[m.group(1)] = None
check("three converged cases echoed",
      sorted(c for c, v in cases.items() if v is not None) == ["base", "bigP2", "hiW1"],
      str(sorted(cases)))
check("stuck marked NONCONVERGED", cases.get("stuck") is None)
check("failed case carries no numbers",
      not re.search(r"multiCase case stuck NONCONVERGED \S", out))

deltas = {}
for m in re.finditer(r"multiCase delta (\w+) manifoldP ([-+0-9.eE]+) lineQ ([-+0-9.eE]+)"
                     r" flowDp ([-+0-9.eE]+)", out):
    deltas[m.group(1)] = [float(m.group(k)) for k in (2, 3, 4)]

# ---- independent re-derivation of every converged case (1e-9) ----
for name in ("base", "hiW1", "bigP2"):
    body = strip_block(text, "multiCase")
    for pat, fld, val in CASE_OVER[name]:
        body = set_field(body, pat, fld, val)
    rc2, out2 = run(body)
    check(f"case {name} re-derivation ran", rc2 == 0)
    indep = resp_from_base(out2, RESP)
    for k in range(3):
        check(f"case {name} {LABELS[k]} == independent solve",
              near(cases[name][k], indep[k]), f"{cases[name][k]!r} vs {indep[k]!r}")

# base case == standing solve of the untouched network
rc3, out3 = run(strip_block(text, "multiCase"))
stand = resp_from_base(out3, RESP)
check("base case == standing base", all(near(cases["base"][k], stand[k]) for k in range(3)))

# ---- failure isolation ----
# the stuck case's independent re-derivation must ALSO report NOT converged
body = set_field(strip_block(text, "multiCase"), r"P3 \{[^}]*\}", "diameter", "0.0005")
rc4, out4 = run(body)
check("stuck re-derivation NOT converged (flag match)",
      rc4 != 0 and "NOT converged" in out4, f"rc={rc4}")
# the batch continued: bigP2 (declared after stuck) solved and matched above;
# also pin its order on stdout
order = [m.group(1) for m in re.finditer(r"multiCase case (\w+)", out)]
check("batch order preserved through the failure",
      order == ["base", "hiW1", "stuck", "bigP2"], str(order))

# ---- cross-case comparison table ----
tcol = re.search(r"multiCase table columns (.+)", out)
check("table columns echo the response labels",
      tcol is not None and tcol.group(1).strip() == " ".join(LABELS),
      str(tcol.group(1) if tcol else None))
trows = {}
for m in re.finditer(r"multiCase table row (\w+) (.+)", out):
    trows[m.group(1)] = m.group(2).split()
check("table has one row per declared case",
      sorted(trows) == ["base", "bigP2", "hiW1", "stuck"], str(sorted(trows)))
for name in ("base", "hiW1", "bigP2"):
    check(f"table row {name} bit-identical to its case line",
          trows[name] == case_tokens[name], f"{trows.get(name)} vs {case_tokens.get(name)}")
check("table row stuck NONCONVERGED", trows.get("stuck") == ["NONCONVERGED"],
      str(trows.get("stuck")))
ts = re.search(r"multiCase table summary cases (\d+) converged (\d+) nonconverged (\d+)", out)
check("table summary counts", ts is not None and ts.groups() == ("4", "3", "1"),
      str(ts.groups() if ts else None))

# ---- deltas == case - first converged case (base) ----
for name in ("hiW1", "bigP2"):
    d = deltas.get(name)
    check(f"delta {name} echoed", d is not None)
    if d:
        for k in range(3):
            check(f"delta {name} {LABELS[k]}",
                  near(d[k], cases[name][k] - cases["base"][k]))
check("no delta for the failed case", "stuck" not in deltas)

# ---- degenerate identity with sensitivity ----
# a single-parameter, multi-value batch: the same W1 pressure sweep solved as
# three multiCase cases must be token-for-token identical to the sensitivity
# sweep of the same values (both schedule the same clone + solve path).
sw_vals = ["2000000", "2200000", "2400000"]
net12 = strip_block(text, "multiCase").replace("tol 1e-16", "tol 1e-12")
sens_body = net12 + (
    "sensitivity { sweep { nodes { W1 { pressure (" + " ".join(sw_vals) + "); } } } "
    "responses { manifoldP { target node; name M; field pressure; } "
    "lineQ { target pipe; name P1; field flow; } "
    "flowDp { target pipe; name P3; field dp; } } }")
mc_body = net12 + "multiCase { cases {"
for i, v in enumerate(sw_vals):
    mc_body += f"c{i} {{ nodes {{ W1 {{ pressure {v}; }} }} }};"
mc_body += ("} responses { manifoldP { target node; name M; field pressure; } "
            "lineQ { target pipe; name P1; field flow; } "
            "flowDp { target pipe; name P3; field dp; } } }")
rcs, outs = run(sens_body)
rcm, outm = run(mc_body)
check("degenerate arms ran", rcs == 0 and rcm == 0)
sp = re.findall(r"sensitivity point \d+ value [-+0-9.eE]+ converged 1 "
                r"manifoldP ([-+0-9.eE]+) lineQ ([-+0-9.eE]+) flowDp ([-+0-9.eE]+)", outs)
mc = re.findall(r"multiCase case c\d converged 1 "
                r"manifoldP ([-+0-9.eE]+) lineQ ([-+0-9.eE]+) flowDp ([-+0-9.eE]+)", outm)
check("degenerate identity: 3 points each", len(sp) == 3 and len(mc) == 3,
      f"{len(sp)} vs {len(mc)}")
for i in range(min(len(sp), len(mc))):
    check(f"degenerate identity point {i} bitwise (string equality)",
          sp[i] == mc[i], f"{sp[i]} vs {mc[i]}")

# ---- byte-identity gate ----
check("strip leaves no multiCase lines", "multiCase" not in out3)
check("base readout identical with/without block",
      [ln for ln in out.splitlines() if "multiCase" not in ln] == out3.splitlines())

# ---- refusals ----
def refuse(tag, body, needle):
    rcx, errx = run(body)
    check(tag, rcx != 0 and needle in errx, errx[-110:])


refuse("duplicate case name",
       text.replace("hiW1  { nodes { W1 { pressure 2400000; } }; };",
                    "hiW1  { nodes { W1 { pressure 2400000; } }; };\n"
                    "        hiW1  { nodes { W1 { pressure 2500000; } }; };"),
       "declared twice")
refuse("unknown node path",
       text.replace("hiW1  { nodes { W1 { pressure 2400000; } }; };",
                    "hiW1  { nodes { Z9 { pressure 2400000; } }; };"),
       "unknown node")
refuse("unknown pipe path",
       text.replace("bigP2 { pipes { P2 { diameter 0.075; } }; };",
                    "bigP2 { pipes { X9 { diameter 0.075; } }; };"),
       "is not in the network")
refuse("bad node field",
       text.replace("W1 { pressure 2400000; }", "W1 { velocity 2400000; }"),
       "nodes field must be pressure")
refuse("negative diameter",
       text.replace("P2 { diameter 0.075; }", "P2 { diameter -0.075; }"),
       "diameter > 0")
refuse("non-scalar override",
       text.replace("W1 { pressure 2400000; }", "W1 { pressure (1 2); }"),
       "override must be a scalar")
refuse("unknown case section",
       text.replace("hiW1  { nodes", "hiW1  { trunks"), "unknown key")
refuse("unknown multiCase key",
       text.replace("multiCase {\n    cases {", "multiCase {\n    report { x 1; }\n    cases {"),
       "unknown key")
refuse("empty cases",
       strip_block(text, "multiCase") +
       "multiCase { cases { }; responses { a { target node; name M; field pressure; } } }",
       "declares no case")
refuse("no responses", strip_block(text, "responses"), "needs a responses")
refuse("bad response target",
       text.replace("target node; name M", "target trunk; name M"),
       "response target must be")

print(f"\n{'PASS' if not fails else 'FAIL'}: {len(fails)} failed")
if fails:
    raise SystemExit("FAILED: " + ", ".join(fails))
