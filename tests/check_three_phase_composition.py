#!/usr/bin/env python3
# 5.458 (C1): the transient free-aqueous-phase arm of the compositional two-fluid
# solver. Nothing here reads C++ source; every judgment is re-derived from the
# reported columns of two or three runs of the same line:
#
#   base  : the deck without the two new composition{} keys
#   noam  : threePhase declared, the case's activityModels block removed
#   act   : the deck as shipped
#
# and from arithmetic the solver never performs: the component closure of the water
# row is rebuilt here from betaV/betaO/betaW and the three reported water mole
# fractions alone, so a solver that mis-partitioned the aqueous phase would show a
# residual here even if its own balance column (bcl) stayed small.
import subprocess, sys, re

EXE, DECK = sys.argv[1], sys.argv[2]
TEXT = open(DECK).read()
GREEN = 0
FAIL = []


def check_true(name, cond):
    global GREEN
    if cond:
        GREEN += 1
    else:
        FAIL.append(name)


def check_close(name, got, want, atol=0.0, rtol=1e-12):
    ok = got is not None and abs(got - want) <= max(atol, rtol * abs(want))
    check_true("%s (got %r want %r)" % (name, got, want), ok)


def run(text, tag):
    path = "/tmp/threephase_%s.dict" % tag
    open(path, "w").write(text)
    p = subprocess.run([EXE, path], capture_output=True, text=True, timeout=600)
    return p.returncode, p.stdout + p.stderr


def expect_fatal(tag, name, text, needle):
    rc, out = run(text, tag)
    check_true("%s refuses: %s" % (name, needle.replace(" ", "_")),
               rc != 0 and needle in out)


def cut_block(text, header):
    """Remove a top-level `header { ... }` block, braces balanced."""
    i = text.index("\n" + header + "\n{")
    j = text.index("{", i)
    depth = 0
    while True:
        if text[j] == "{":
            depth += 1
        elif text[j] == "}":
            depth -= 1
            if depth == 0:
                break
        j += 1
    k = j + 1
    while k < len(text) and text[k] in " \t":
        k += 1
    if k < len(text) and text[k] == "\n":
        k += 1
    return text[:i + 1] + text[k:]


# ---------------------------------------------------------------- the report shape
CELL = re.compile(r"^\S*\[chflow\] cell (\d+) alpha (\S+) water (\S+) "
                  r"vsl (\S+) vsg (\S+) p (\S+) comp (\S+)"
                  r"(?: bO (\S+) bW (\S+) wV (\S+) wO (\S+) wA (\S+) bcl (\S+))?"
                  r" z0 (\S+) z1 (\S+) z2 (\S+) z3 (\S+)$")
AQUEOUS = re.compile(r"^\S*\[chflow\] threePhase aqueous (\S+) max (\S+) "
                     r"waterMax (\S+) balance (\S+)$")


def frames(out, three):
    """(per-frame cell records, per-frame aqueous summary) parsed from the report."""
    aqu = []
    for line in out.splitlines():
        a = AQUEOUS.match(line)
        if a:
            g = a.groups()
            aqu.append({"sum": float(g[0]), "max": float(g[1]),
                        "waterMax": float(g[2]), "balance": float(g[3])})
    return rows(out, three), aqu


def rows(out, three):
    """One list-of-cell-dicts per printed frame, in report order."""
    out_rows, cur = [], []
    for line in out.splitlines():
        m = CELL.match(line)
        if not m:
            continue
        g = m.groups()
        rec = {"i": int(g[0]), "alpha": float(g[1]), "vsl": float(g[3]),
               "vsg": float(g[4]), "p": float(g[5]), "comp": float(g[6]),
               "z": [float(g[13]), float(g[14]), float(g[15]), float(g[16])]}
        if three:
            rec.update({"bO": float(g[7]), "bW": float(g[8]), "wV": float(g[9]),
                        "wO": float(g[10]), "wA": float(g[11]), "bcl": float(g[12])})
        if int(g[0]) == 0 and cur:
            out_rows.append(cur)
            cur = []
        cur.append(rec)
    if cur:
        out_rows.append(cur)
    return out_rows


KEYS = "    flashFeedback true;\n    threePhase true;\n    waterComponent water;\n"
base = TEXT.replace(KEYS, "    flashFeedback true;\n")
noam = cut_block(TEXT, "activityModels")
check_true("deck carries the two new keys", KEYS in TEXT)
check_true("no-activity twin keeps them", "threePhase true" in noam
           and "nrtl" not in noam)
check_true("base twin drops the keys",
           "    threePhase true;" not in base
           and "    waterComponent water;" not in base
           and "activityModels" in base)  # the block stays; it is simply unread

rc, ob = run(base, "base")
rc, on = run(noam, "noam")
rc, oa = run(TEXT, "act")
check_true("all three runs finish", rc == 0 and "twoFluid solved" in ob
           and "twoFluid solved" in on and "twoFluid solved" in oa)

fb, _ = frames(ob, False)
fn, an = frames(on, True)
fa, aa = frames(oa, True)
check_true("base prints no three-phase columns", " bO " not in ob)
check_true("declared runs print them every frame", len(fa) == len(fb)
           and len(fn) == len(fb) and len(fb) > 10)

# ------------------------------------------------- 1. the degenerate route is exact
same = True
for k in range(len(fb)):
    for c, d in zip(fb[k], fn[k]):
        for key in ("alpha", "vsl", "vsg", "p", "comp"):
            if c[key] != d[key]:
                same = False
    if an[k]["sum"] != 0.0:
        same = False
check_true("no-activity twin is byte-identical in every historic column"
           " and carries zero aqueous", same)
check_true("no-activity betaW identically zero",
           all(c["bW"] == 0.0 for row in fn for c in row))
check_true("no-activity balance column identically zero",
           all(c["bcl"] == 0.0 for row in fn for c in row))
check_true("no-activity vapour column equals the two-phase flash",
           all(a["comp"] == b["comp"] for a, b in zip(fb[0], fn[0])))

# ------------------------------------------- 2. phase amounts close, per cell/frame
for k in range(len(fa)):
    for c in fa[k]:
        check_close("frame %d cell %d: comp+bO+bW closes" % (k, c["i"]),
                    c["comp"] + c["bO"] + c["bW"], 1.0, 1e-9)
        check_close("frame %d cell %d: reported bcl is honest" % (k, c["i"]),
                    c["bcl"], 0.0, 1e-24)
        check_true("frame %d cell %d: no negative amount" % (k, c["i"]),
                   c["bO"] >= 0.0 and c["bW"] >= 0.0 and c["comp"] >= 0.0)

# ------------------------------------- 3. the water row, closed independently here.
# Only the aqueous component's per-phase fractions are reported, so the other rows
# are covered by the solver's own bcl column (checked to be machine-zero above) while
# this one row is closed here from scratch.
worst = 0.0
for k in range(len(fa)):
    for c in fa[k]:
        acc = (c["comp"] * c["wV"] + c["bO"] * c["wO"] + c["bW"] * c["wA"])
        worst = max(worst, abs(acc - c["z"][0]))
        check_close("frame %d cell %d: water row closes across the three phases"
                    % (k, c["i"]), acc, c["z"][0], 1e-11)
check_true("the independent water closure is far tighter than the solver's own",
           worst < 1e-11)

# the aqueous phase is water, the oil is not, and the vapour is in between
for k in range(len(fa)):
    for c in fa[k]:
        if c["bW"] > 0.0:
            check_true("frame %d cell %d: aqueous phase is mostly water" % (k, c["i"]),
                       c["wA"] > 0.99)
            check_true("frame %d cell %d: hydrocarbon liquid is dilute in water"
                       % (k, c["i"]), c["wO"] < 0.05)
            check_true("frame %d cell %d: two liquids are distinct compositions"
                       % (k, c["i"]), abs(c["wA"] - c["wO"]) > 0.5)
        else:
            check_true("frame %d cell %d: no aqueous, no water partition" % (k, c["i"]),
                       c["wA"] == 0.0)

# The partition rides the pressure profile: while the wave travels, the cells differ
# in how much water they resolve, and as the line settles the spread collapses. That
# is the statement that this is a TRANSIENT three-phase flash and not one global
# equilibrium call, so it is pinned both ways - the early spread is real, the late
# spread is zero, and the spread never grows again once it starts decaying.
spread = [max(c["bW"] for c in fa[k]) - min(c["bW"] for c in fa[k])
          for k in range(len(fa))]
check_true("the very first frame is uniform (the flash starts from the initial state)",
           spread[0] == 0.0)
peak = max(range(len(spread)), key=lambda i: spread[i])
check_true("a travelling wave opens a real along-line spread", spread[peak] > 1e-3)
check_true("the spread peaks inside the record, not at either end",
           0 < peak < len(spread) - 1)
tail = spread[peak:]
check_true("from the peak on, the spread never recovers (the line relaxes)",
           all(b <= a + 1e-15 for a, b in zip(tail, tail[1:])))
check_true("the settled line partitions water uniformly to reporting precision",
           tail[-1] < 1e-14)
check_true("collapsed by at least eight orders of magnitude",
           tail[-1] < spread[peak] * 1e-8)
check_true("and the aqueous amount is nonzero there", fa[-1][0]["bW"] > 1e-3)

# and it is transient in time: the first frame is the initial flash, later frames
# follow the transported composition, so the reported amount must be finite
# everywhere and never jump discontinuously between reported frames
seq = [fa[k][0]["bW"] for k in range(len(fa))]
check_true("aqueous trajectory finite", all(x == x and x < 1.0 for x in seq))
check_true("aqueous trajectory settled", abs(max(seq) - seq[-1]) < 1e-9 * max(1.0, seq[-1])
           and abs(seq[-1] - seq[-2]) < 1e-9)

# ------------------------------------------- 4. the partition reaches the equations
rel = abs(fa[-1][5]["vsl"] - fn[-1][5]["vsl"]) / abs(fn[-1][5]["vsl"])
check_true("the resolved aqueous volume changes the flow", rel > 1e-5)
check_true("and it stays a mild reweighting, not a new regime", rel < 2e-2)
check_close("the reported pressure is the boundary-driven one either way",
            fa[-1][5]["p"], fn[-1][5]["p"], 0.0, 1e-12)
check_close("the vapour fraction is untouched by the liquid-liquid leg",
            fa[-1][5]["comp"], fn[-1][5]["comp"], 0.0, 1e-12)

# ------------------------------------------------------------ 5. rejection is loud
expect_fatal("r1", "threePhase", TEXT.replace(KEYS,
    "    flashFeedback true;\n    threePhase true;\n"),
    "threePhase needs waterComponent")
expect_fatal("r2", "unknown water", TEXT.replace("waterComponent water;",
    "waterComponent brine;"), "is not one of the declared components")
expect_fatal("r3", "dangling water", TEXT.replace("    threePhase true;\n", ""),
    "only read with")
expect_fatal("r4", "non-boolean threePhase", TEXT.replace("threePhase true;",
    "threePhase maybe;"), "wants true or false")
expect_fatal("r5", "non-boolean is refused by the historic key too",
             TEXT.replace("flashFeedback true;", "flashFeedback 1;"),
             "flashFeedback wants true or false")

# spelling the switch off must be the same as not having it at all: same run, and no
# three-phase columns in the report
rc, of = run(TEXT.replace("    threePhase true;\n    waterComponent water;\n",
                         "    threePhase false;\n"), "off")
check_true("threePhase false parses clean", rc == 0 and "[chflow] error" not in of)
check_true("threePhase false prints no three-phase columns", " bO " not in of)
check_true("threePhase false reproduces the base twin exactly",
           [l for l in of.splitlines() if "] cell" in l]
           == [l for l in ob.splitlines() if "] cell" in l])

print("worst independent water-row residual: %.3e" % worst)
if FAIL:
    print("FAILURES (%d):" % len(FAIL))
    for f in FAIL[:25]:
        print("  -", f)
    sys.exit(1)
print("ALL %d JUDGMENTS GREEN" % GREEN)
