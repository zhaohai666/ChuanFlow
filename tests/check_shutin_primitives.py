#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""5.405 (T5, §11): the shut-in / start-up primitive.

The primitive is NAMING, not a second code path: `shutIn`/`startup` write the
same schedule fields the raw valveClose/valveOpen (pipe), schedule{close,open}
(source) and schedule{stop{...}} (two-phase inlet) keys write. So the first
class of anchors is an identity: an alias run and its handwritten twin must
report the same numbers, and the only difference allowed in the alias output is
the new `event` journal.

Anchors:
  A  equivalence, four pairs (alias minus its `event` lines == twin, byte-exact)
  B  the journal itself: which element, which phase order, at which clock, and
     what the committed row actually charged there
  C  the physics the primitive is supposed to make readable: a closed valve
     chokes the line and a reopened one lets it run again; a shut-in source
     lets the line drain its inventory
  D  twelve malformed declarations must refuse loudly (one answer per element)
  E  a case that declares no primitive prints no journal at all
"""

import os
import re
import subprocess
import sys

CASES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "cases")
TRANIENT = sys.argv[1] if len(sys.argv) > 1 else None
TWOFUID = sys.argv[2] if len(sys.argv) > 2 else None
if not TRANIENT or not TWOFUID:
    sys.exit("usage: check_shutin_primitives.py <chflow-1d-transient> "
             "<chflow-1d-twofluid>")

FAILED = []
PASSED = [0]


def check(name, ok, detail=""):
    if ok:
        PASSED[0] += 1
        print("  ok   %s%s" % (name, (" -- " + detail) if detail else ""))
    else:
        FAILED.append(name)
        print("  FAIL %s%s" % (name, (" -- " + detail) if detail else ""))


def run(binary, case_path):
    p = subprocess.run([binary, case_path], stdout=subprocess.PIPE,
                       stderr=subprocess.STDOUT, universal_newlines=True)
    return p.returncode, p.stdout


def strip_journal(out):
    return "".join(l for l in out.splitlines(True)
                   if " event " not in l)


def events(out):
    """[(kind, name, phase, t, value)] in journal order."""
    pat = re.compile(r"\[chflow\] event (\S+) (\S+) (\S+) t (\S+) value (\S+)")
    return [(m.group(1), m.group(2), m.group(3), float(m.group(4)),
             float(m.group(5))) for m in pat.finditer(out)]


def series(out, pat):
    """[(t, value)] for a `[chflow] t X` clock plus a per-frame line pattern."""
    t = None
    out_pairs = []
    for line in out.splitlines():
        m = re.match(r"\[chflow\] t (\S+)$", line.strip())
        if m:
            t = float(m.group(1))
            continue
        m = re.match(pat, line.strip())
        if m and t is not None:
            out_pairs.append((t, float(m.group(1))))
    return out_pairs


def at(pairs, want):
    """the sample at the clock closest to `want`"""
    if not pairs:
        return None
    return min(pairs, key=lambda x: abs(x[0] - want))


# ---------------------------------------------------------------- A: identity
PAIRS = [("transientShutIn", "chflow-1d-transient", TRANIENT),
         ("transientSourceCycle", "chflow-1d-transient", TRANIENT),
         ("transientSourceShutOnly", "chflow-1d-transient", TRANIENT),
         ("twoFluidShutIn", "chflow-1d-twofluid", TWOFUID)]
alias_out = {}
twin_out = {}
for stem, _tag, binary in PAIRS:
    rc_a, out_a = run(binary, os.path.join(CASES, stem + "Alias", "case.dict"))
    rc_r, out_r = run(binary, os.path.join(CASES, stem + "Ref", "case.dict"))
    alias_out[stem] = out_a
    twin_out[stem] = out_r
    same = strip_journal(out_a) == out_r
    check("A %s alias == handwritten twin" % stem, same and rc_a == 0
          and rc_r == 0,
          "rc %d/%d, %d vs %d chars after dropping the journal"
          % (rc_a, rc_r, len(strip_journal(out_a)), len(out_r)))

# ------------------------------------------------------------- B: the journal
ev = events(alias_out["transientShutIn"])
phases = [e[2] for e in ev if e[0] == "pipe"]
check("B pipe journal runs the full cycle",
      phases == ["open", "rampClose", "closed", "rampOpen", "open"], str(phases))
kv_open = [e[4] for e in ev if e[0] == "pipe" and e[2] == "open"]
kv_closed = [e[4] for e in ev if e[0] == "pipe" and e[2] == "closed"]
check("B pipe journal reports the open K then the closed K",
      kv_open and abs(kv_open[0] - 20.0) < 1e-9
      and kv_closed and kv_closed[0] >= 1.0e12 * 0.99,
      "open %s closed %s" % (kv_open, kv_closed))
t_close = [e[3] for e in ev if e[2] == "rampClose"]
t_hold = [e[3] for e in ev if e[2] == "closed"]
t_re = [e[3] for e in ev if e[2] == "rampOpen"]
check("B the close window is the declared [2, 6] and the reopen [10, 14]",
      t_close and 2.0 <= t_close[0] < 6.0
      and t_hold and 6.0 <= t_hold[0] < 10.0
      and t_re and 10.0 <= t_re[0] < 14.0,
      "%s / %s / %s" % (t_close, t_hold, t_re))

ev = events(alias_out["transientSourceCycle"])
phases = [e[2] for e in ev]
check("B source journal runs off -> rampUp -> on -> rampDown -> off",
      phases == ["off", "rampUp", "on", "rampDown", "off"], str(phases))
vals = [e[4] for e in ev]
check("B the source journal reports the rates it was given",
      vals[0] == 0.0 and abs(vals[2] - 0.008) < 1e-12 and vals[4] == 0.0
      and 0.0 < vals[1] < 0.008 and 0.0 < vals[3] < 0.008,
      str(["%.4g" % v for v in vals]))

ev = events(alias_out["transientSourceShutOnly"])
check("B a bare shut-in journals on -> rampDown -> off, no start-up",
      [e[2] for e in ev] == ["on", "rampDown", "off"]
      and abs(ev[0][4] - 0.006) < 1e-12 and ev[2][4] == 0.0,
      str([(e[2], round(e[3], 2), e[4]) for e in ev]))
check("B the twin (raw keys) prints no journal",
      not events(twin_out["transientShutIn"])
      and not events(twin_out["transientSourceCycle"])
      and not events(twin_out["transientSourceShutOnly"]))

# ------------------------------------------------------------- C: the physics
q = series(alias_out["transientShutIn"], r"\[chflow\] pipe LINE Q (\S+)")
closed = [abs(v) for t, v in q if 7.0 <= t <= 9.0]
open_after = [abs(v) for t, v in q if t >= 19.0]
check("C the closed valve chokes the line", closed and max(closed) < 1e-6,
      "max |Q| in [7, 9] s = %.3g" % max(closed))
check("C the reopened line runs again",
      open_after and min(open_after) > 100.0 * max(closed),
      "Q(end) %.3g vs Q(closed) %.3g" % (min(open_after), max(closed)))

q = series(alias_out["transientSourceShutOnly"], r"\[chflow\] pipe LINE Q (\S+)")
s_on = at(q, 9.0)
s_off = at(q, 24.0)
check("C the shut-in leaves the line to drain its inventory",
      s_on and s_off and s_off[1] < 0.5 * s_on[1],
      "Q(9) %.4g -> Q(24) %.4g" % (s_on[1], s_off[1]))
p = series(alias_out["transientSourceShutOnly"],
           r"\[chflow\] node TANK p (\S+)")
pk = max(v for t, v in p if t <= 10.0)
pe = [v for t, v in p if t >= 23.0]
check("C the pressure that the inflow packed up falls back once it shuts in",
      pe and pe[0] < pk, "peak %.4g Pa, end %.4g Pa" % (pk, pe[0]))

cells = []
for line in alias_out["twoFluidShutIn"].splitlines():
    m = re.match(r"\[chflow\] cell (\d+) alpha (\S+) .* vsl (\S+) vsg (\S+) "
                 r"p (\S+)", line.strip())
    if m:
        cells.append((int(m.group(1)), float(m.group(3)), float(m.group(4)),
                      float(m.group(5))))
last = cells[-20:] if len(cells) >= 20 else cells
check("C the two-phase inlet holds shut: imposed velocities exactly zero",
      all(v == 0.0 and g == 0.0 for _i, v, g, _p in last),
      "%d cells in the last frame" % len(last))
first = cells[:20]
check("C the pre-shut-in frames were actually flowing",
      first and any(v > 0.0 for _i, v, _g, _p in first),
      "max vsl in the first frame %.4g" % max(v for _i, v, _g, _p in first))

# ------------------------------------------------------------- D: refusals
TMP = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_shutin_tmp")
os.makedirs(TMP, exist_ok=True)


def refuse(name, binary, case_stem, old, new, needle):
    src = os.path.join(CASES, case_stem + "Alias", "case.dict")
    text = open(src, encoding="utf-8").read()
    if text.count(old) != 1:
        check(name, False, "case text anchor hit %d times" % text.count(old))
        return
    path = os.path.join(TMP, "case.dict")
    open(path, "w", encoding="utf-8").write(text.replace(old, new, 1))
    rc, out = run(binary, path)
    hit = [l for l in out.splitlines() if "error" in l and needle in l]
    check(name, rc != 0 and bool(hit),
          ("rc %d" % rc) if hit else ("rc %d, no '%s' in output: %s"
                                      % (rc, needle, out.strip()[-160:])))


refuse("D pipe: shutIn beside valveClose is one valve priced twice",
       TRANIENT, "transientShutIn",
       "shutIn  { at 2; ramp 4; closedK 1.0e12; }",
       "shutIn  { at 2; ramp 4; closedK 1.0e12; }\n        valveClose "
       "{ start 3; end 5; closedK 9.0e11; }", "primitive and the raw")
refuse("D pipe: a closed K not tighter than the open K is a knob, not an event",
       TRANIENT, "transientShutIn", "closedK 1.0e12", "closedK 10",
       "must exceed the open")
refuse("D pipe: a negative close time is refused",
       TRANIENT, "transientShutIn", "shutIn  { at 2;", "shutIn  { at -2;",
       "non-negative seconds")
refuse("D pipe: startup alone (no shut-in to reopen from) is refused",
       TRANIENT, "transientShutIn",
       "shutIn  { at 2; ramp 4; closedK 1.0e12; }\n", "",
       "needs a valveClose block")
refuse("D source: startup beside a raw schedule block",
       TRANIENT, "transientSourceCycle",
       "startup { at 2; ramp 3; rate 0.008; }",
       "startup { at 2; ramp 3; rate 0.008; }\n        schedule { openRate "
       "0.008; close { start 2; end 5; } }", "primitive and a schedule block")
refuse("D source: startup without a target rate",
       TRANIENT, "transientSourceCycle",
       "startup { at 2; ramp 3; rate 0.008; }", "startup { at 2; ramp 3; }",
       "needs a")
refuse("D source: a bare shut-in with no rate to hold",
       TRANIENT, "transientSourceShutOnly",
       "TANK { node TANK; rate 0.006; shutIn { at 10; ramp 2; } }",
       "TANK { node TANK; shutIn { at 10; ramp 2; } }",
       "the rate must be declared")
refuse("D source: a shut-in cannot precede the start-up ramp",
       TRANIENT, "transientSourceCycle", "shutIn  { at 12; ramp 2; }",
       "shutIn  { at 3; ramp 2; }", "must not start before the startup")
refuse("D inlet: a shut-in on a imposed-pressure boundary prices nothing",
       TWOFUID, "twoFluidShutIn",
       'outlet { type fixedPressure; p 8.0e6; }',
       'outlet { type fixedPressure; p 8.0e6; shutIn { at 60; } }',
       "must be phaseRates")
refuse("D inlet: shutIn beside a raw schedule block",
       TWOFUID, "twoFluidShutIn", "shutIn { at 60; }",
       "shutIn { at 60; } schedule { stop { t 90; vsl 0; vsg 0; } }",
       "one table prices the inlet")
refuse("D inlet: a staircase needs a whole number of steps",
       TWOFUID, "twoFluidShutIn", "shutIn { at 60; }",
       "shutIn { at 60; ramp 10; steps 2.5; }", "whole number")
refuse("D inlet: a start-up at t = 0 is the scalar rate, not an event",
       TWOFUID, "twoFluidShutIn", "shutIn { at 60; }",
       "startup { at 0; vsl 0.25; vsg 2.5; }", "needs at > 0")

# ------------------------------------------------------------- E: silence
rc, out = run(TRANIENT, os.path.join(CASES, "transientValve", "case.dict"))
check("E the pre-existing raw-key case prints no journal",
      rc == 0 and not events(out), "%d event lines" % len(events(out)))

for f in os.listdir(TMP):
    os.remove(os.path.join(TMP, f))
os.rmdir(TMP)

print("%s: %d anchors, %d failed" % (os.path.basename(__file__),
                                     PASSED[0], len(FAILED)))
sys.exit(1 if FAILED else 0)
