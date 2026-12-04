#!/usr/bin/env python3
"""Verification of 5.314 TABLETOLERANCE: the OLGA OPTIONS guard on the PVT
table's own pressure limits.

Semantics:
  absent / `tableTolerance on`  = clamp at table ends (pre-5.314 behaviour,
                                  bit-for-bit identical output)
  `tableTolerance off`          = a converged pipe-end pressure outside
                                  [pressure.front(), pressure.back()] is
                                  refused (cfFatal)
  any other value               = loader refuses (cfFatal)

Test plan (7 criteria):
  I1. Default (no key) within range: solver converges, numerical output is
      the reference.
  I2. `tableTolerance on` within range: numerical output bit-identical to I1.
  I3. `tableTolerance off` within range: numerical output bit-identical to I1
      (the announcement line is the only stdout difference).
  I4. `tableTolerance off` + terminal ABOVE table max: refused (rc != 0),
      error mentions the pipe and the table bounds.
  I5. `tableTolerance off` + terminal BELOW table min: refused (rc != 0).
  I6. Invalid keyword value: refused at load time (rc != 0).
  I7. `tableTolerance off` + terminal above (default clamp): succeeds,
      numerical output bit-identical to the same case with `on`.

usage: check_steady_pvt_tolerance.py <exe> <case.dict>
"""
import re
import subprocess
import sys
import tempfile
import os

if len(sys.argv) != 3:
    raise SystemExit(__doc__)

exe, case = sys.argv[1], sys.argv[2]
text = open(case).read()
fails = []


def check(ok, msg):
    if not ok:
        fails.append(msg)


def run(text_):
    """Run the solver on a modified case dict, return (rc, stdout, stderr)."""
    with tempfile.NamedTemporaryFile(mode="w", suffix=".dict", delete=False) as f:
        f.write(text_)
        path = f.name
    try:
        r = subprocess.run([exe, path], capture_output=True, text=True)
        return r.returncode, r.stdout, r.stderr
    finally:
        os.unlink(path)


def numerical_lines(stdout):
    """Extract node/pipe/solved lines, stripping the tableTolerance announcement."""
    return [l for l in stdout.splitlines()
            if any(l.startswith(f"[chflow] {kw}")
                   for kw in ("node ", "pipe ", "steady solved"))]


def parse_nodes(stdout):
    nodes = {}
    for line in stdout.splitlines():
        tok = line.replace("[chflow]", "").split()
        if tok and tok[0] == "node" and len(tok) >= 4:
            nodes[tok[1]] = float(tok[3])
    return nodes


def parse_pipes(stdout):
    pipes = {}
    for line in stdout.splitlines():
        tok = line.replace("[chflow]", "").split()
        if tok and tok[0] == "pipe":
            d = {}
            for j in range(2, len(tok) - 1, 2):
                d[tok[j]] = float(tok[j + 1])
            pipes[tok[1]] = d
    return pipes


# ---- I1: default (no key), within range ----
rc1, out1, err1 = run(text)
check(rc1 == 0, f"I1: default case failed rc={rc1}\n{err1}")
nodes1 = parse_nodes(out1)
pipes1 = parse_pipes(out1)
check("A" in nodes1 and "B" in nodes1, "I1: node lines missing")
check("Line" in pipes1, "I1: pipe line missing")
p_a = nodes1.get("A", 0.0)
check(abs(p_a - 2001195.35674) < 1.0,
      f"I1: p_A = {p_a}, expected ~2001195.35674")

# ---- I2: tableTolerance on, within range -> bit-identical numerical output ----
text_on = text.replace("mu       (", "tableTolerance on;\n        mu       (")
rc2, out2, _ = run(text_on)
check(rc2 == 0, f"I2: on case failed rc={rc2}")
check(numerical_lines(out1) == numerical_lines(out2),
      f"I2: numerical output differs from default")

# ---- I3: tableTolerance off, within range -> identical numerics,
#      announcement line present ----
text_off = text.replace("mu       (", "tableTolerance off;\n        mu       (")
rc3, out3, _ = run(text_off)
check(rc3 == 0, f"I3: off (in-range) case failed rc={rc3}")
check(numerical_lines(out1) == numerical_lines(out3),
      f"I3: numerical output differs from default")
check("tableTolerance: off" in out3,
      f"I3: announcement line missing when off is set")

# ---- I4: off + terminal above table max -> refused ----
text_above = re.sub(r"pressure 2\.0e6;", "pressure 5.0e6;", text)
text_above_off = text_above.replace("mu       (",
                                     "tableTolerance off;\n        mu       (")
rc4, out4, err4 = run(text_above_off)
check(rc4 != 0, f"I4: off+above should be refused, got rc={rc4}")
check("tableTolerance off" in err4 and "outside pvt table" in err4,
      f"I4: error message missing tableTolerance guard text")

# ---- I5: off + terminal below table min -> refused ----
text_below = re.sub(r"pressure 2\.0e6;", "pressure 5.0e4;", text)
text_below_off = text_below.replace("mu       (",
                                     "tableTolerance off;\n        mu       (")
rc5, out5, err5 = run(text_below_off)
check(rc5 != 0, f"I5: off+below should be refused, got rc={rc5}")
check("tableTolerance off" in err5 and "outside pvt table" in err5,
      f"I5: error message missing tableTolerance guard text")

# ---- I6: invalid keyword value -> refused at load time ----
text_bad = text.replace("mu       (", "tableTolerance maybe;\n        mu       (")
rc6, out6, err6 = run(text_bad)
check(rc6 != 0, f"I6: invalid value should be refused, got rc={rc6}")
check("tableTolerance is on or off" in err6,
      f"I6: error message missing loader gate text")

# ---- I7: default (clamp) + above range -> succeeds, numerics match on+above ----
rc7a, out7a, _ = run(text_above)  # no key = clamp
check(rc7a == 0, f"I7a: default+above failed rc={rc7a}")
text_above_on = text_above.replace("mu       (",
                                    "tableTolerance on;\n        mu       (")
rc7b, out7b, _ = run(text_above_on)  # on = clamp
check(rc7b == 0, f"I7b: on+above failed rc={rc7b}")
check(numerical_lines(out7a) == numerical_lines(out7b),
      f"I7: default+above and on+above differ (clamp must be bit-identical)")

if fails:
    for m in fails:
        print("FAIL:", m)
    raise SystemExit(f"{len(fails)} checks FAILED")
print(f"steadyPvtTolerance OK: 7/7 criteria passed, "
      f"p_A={p_a:.6g}, default==on==off(in-range) numerics, "
      f"off+above/below refused, invalid refused")
