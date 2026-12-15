#!/usr/bin/env python3
"""5.474 (F1): SLUGCALC statistics output surface on the slugTracking event
ledger (chflow-1d-twofluid).

usage: check_two_fluid_slug_stats_out.py <exe> <case.dict>

The app accumulates the 5.161 event journal (GEN/MERGE/OUT) on its own
cursor and prints one `slugStats` line per frame when
slugTracking{ statsOut true; } is declared:
    slugStats t <t> gen <n> merge <m> out <o>
              meanVolume <V> meanLength <L> freq <f>
where (over all GEN events so far)
    V = mean(inv * A)       A = pi D^2 / 4 (the declared bore)
    L = mean(xF - xR)
    f = (gen - 1) / (t_lastGEN - t_firstGEN)      (0 while gen < 2)
Pure readout: the hydraulics of the declared case are byte-identical to the
same case with the statsOut key removed once the slugStats lines are
stripped. The checker re-derives every statistic from the printed event
lines alone (no C++ code mirrored), checks the per-frame accumulation and
the loud rejections of a malformed declaration.
"""
import math
import os
import re
import subprocess
import sys
import tempfile

if len(sys.argv) != 3:
    raise SystemExit(__doc__)
EXE, CASE = sys.argv[1:3]
BASE = open(CASE).read()

FAILS = []


def ok(name, cond, detail=""):
    print(("ok:   " if cond else "FAIL: ") + name + (f" ({detail})" if detail else ""))
    if not cond:
        FAILS.append(name)


def run_text(text):
    fd, path = tempfile.mkstemp(suffix=".dict")
    with os.fdopen(fd, "w") as fh:
        fh.write(text)
    try:
        r = subprocess.run([EXE, path], capture_output=True, text=True,
                           timeout=120)
        return r.returncode, r.stdout + r.stderr
    finally:
        os.unlink(path)


def parse(out):
    frames = []          # t per frame
    events = []          # (kind, t, L, inv)
    stats = []           # dict per frame
    for line in out.splitlines():
        body = line.replace("[chflow] ", "")
        tok = body.split()
        if not tok:
            continue
        if tok[0] == "t" and len(tok) >= 2:
            frames.append(float(tok[1]))
        elif tok[0] == "slugtrack" and "event" in tok:
            kind = tok[tok.index("event") + 1]
            if kind in ("GEN", "MERGE", "OUT"):
                d = {}
                for j in range(2, len(tok) - 1):
                    if tok[j] in ("t", "L", "inv"):
                        d[tok[j]] = float(tok[j + 1])
                events.append((kind, d["t"], d["L"], d["inv"]))
        elif tok[0] == "slugStats":
            d = {"t": float(tok[tok.index("t") + 1])}
            for key in ("gen", "merge", "out"):
                d[key] = int(tok[tok.index(key) + 1])
            for key in ("meanVolume", "meanLength", "freq"):
                d[key] = float(tok[tok.index(key) + 1])
            stats.append(d)
    return frames, events, stats


rc, out = run_text(BASE)
ok("declared case ran", rc == 0, f"rc={rc}")
frames, events, stats = parse(out)

# expected statistics from the event ledger alone
gen = [e for e in events if e[0] == "GEN"]
mer = [e for e in events if e[0] == "MERGE"]
outv = [e for e in events if e[0] == "OUT"]
ok("event ledger has the expected shape (3 GEN / 1 MERGE / 2 OUT)",
   (len(gen), len(mer), len(outv)) == (3, 1, 2),
   f"gen={len(gen)} merge={len(mer)} out={len(outv)}")

m_d = re.search(r"\bdiameter\s+([-\d.eE+]+)\s*;", BASE)
D = float(m_d.group(1))
area = math.pi * D * D / 4.0
mean_vol = sum(e[3] for e in gen) * area / len(gen)
mean_len = sum(e[2] for e in gen) / len(gen)
ts = [e[1] for e in gen]
freq = (len(gen) - 1) / (max(ts) - min(ts))

ok("one slugStats line per emitted frame", len(stats) == len(frames),
   f"{len(stats)} vs {len(frames)}")
ok("the last frame's counts equal the ledger",
   (stats[-1]["gen"], stats[-1]["merge"], stats[-1]["out"])
   == (len(gen), len(mer), len(outv)),
   str({k: stats[-1][k] for k in ("gen", "merge", "out")}))
ok("mean slug volume = mean(inv * A) at GEN",
   abs(stats[-1]["meanVolume"] - mean_vol) <= 1e-9 * abs(mean_vol),
   f"got {stats[-1]['meanVolume']:.17g} want {mean_vol:.17g}")
ok("mean slug length = mean(L) at GEN",
   abs(stats[-1]["meanLength"] - mean_len) <= 1e-9 * abs(mean_len),
   f"got {stats[-1]['meanLength']:.17g} want {mean_len:.17g}")
ok("slug frequency = (gen-1)/(t_last - t_first)",
   abs(stats[-1]["freq"] - freq) <= 1e-8 * abs(freq),
   f"got {stats[-1]['freq']:.17g} want {freq:.17g}")

# frame 0 is before any step: the line is present with zero counts
ok("frame 0 reports zero accumulated slugs",
   (stats[0]["gen"], stats[0]["merge"], stats[0]["out"]) == (0, 0, 0)
   and stats[0]["meanVolume"] == 0.0 and stats[0]["freq"] == 0.0,
   str(stats[0]))

# per-frame accumulation is monotone in the counts and constant means after
# the last GEN
for k in range(1, len(stats)):
    if stats[k]["gen"] < stats[k - 1]["gen"] or \
       stats[k]["merge"] < stats[k - 1]["merge"] or \
       stats[k]["out"] < stats[k - 1]["out"]:
        ok(f"frame {k} counts monotone", False)
        break
else:
    ok("counts are monotone across frames", True)

final_gen = stats[-1]["gen"]
after = [s for s in stats if s["gen"] == final_gen]
ok("means are frozen once every GEN has landed",
   after and all(abs(s["meanVolume"] - stats[-1]["meanVolume"]) == 0.0
                 for s in after),
   f"{len(after)} frames at final gen")

# ---- the twin without statsOut: no slugStats line, hydraulics identical ----
twin = BASE.replace("    statsOut true;\n", "", 1)
ok("twin text differs only by the statsOut key", twin != BASE)
rc2, out2 = run_text(twin)
ok("keyless twin ran", rc2 == 0, f"rc={rc2}")
ok("keyless twin prints no slugStats line", "slugStats" not in out2)
strip1 = [l for l in out.splitlines() if "slugStats" not in l]
strip2 = out2.splitlines()
# ignore the declaration header lines of the two-fluid app (identical here);
# compare the whole trace after removing slugStats lines
ok("declared hydraulics are byte-identical to the keyless twin",
   strip1 == strip2, f"{len(strip1)} vs {len(strip2)} lines")

# ---- refusals --------------------------------------------------------------
def refused(text, needle, what):
    rc, o = run_text(text)
    ok("reject: " + what, rc != 0 and needle in o, f"rc={rc}")


refused(BASE.replace("    statsOut true;\n", "    statsOut maybe;\n"),
        "statsOut must be true or false", "non-boolean statsOut")
refused(BASE.replace("    enable true;\n", "    enable false;\n"),
        "statsOut needs an enabled slugTracking", "statsOut with enable false")

if FAILS:
    print(f"\n{len(FAILS)} slugStats-out check(s) failed")
    raise SystemExit(1)
print(f"slugStats-out: {len(frames)} frames, {len(gen)} GEN / {len(mer)} MERGE"
      f" / {len(outv)} OUT, meanVolume {mean_vol:.9g} meanLength"
      f" {mean_len:.9g} freq {freq:.9g} - all checks passed")
