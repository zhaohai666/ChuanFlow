#!/usr/bin/env python3
"""5.277 verification: slug STATISTICS on a SYNTHETIC PERIODIC train.

usage: check_two_fluid_slug_stats.py <exe> <case.dict> <tmpdir>

The emergent slug readers (5.160 slug{}, 5.161 slugTracking{}) measure the
field; this block validates the STATISTICS machinery against a synthetic
periodic train: fronts are born at the inlet every `period` seconds of the
kernel's own clock and travel at the declared constant `velocity`; the probe
at arc position `probe` counts every passage. The measured period, wavelength
and frequency are closed forms:

    period    = (t_last - t_first)/(count - 1) = declared period exactly
    length    = velocity * period              = declared length exactly
    frequency = 1 / period                     = declared frequency exactly

The checker replicates the kernel's detection on its own accumulated clock
(same IEEE 754 sequence as the kernel, bit-exact) and ties every reported
statistic to its analytical value at 1e-12. Pure readout: the synthetic
train moves no field, so the hydraulics are byte-identical to the passive
twin once the `slugstat` line is stripped. Loud refusals close the deck.
"""
import re
import subprocess
import sys
from pathlib import Path

if len(sys.argv) != 4:
    raise SystemExit(__doc__)

EXE, CASE, TMP = sys.argv[1], Path(sys.argv[2]), Path(sys.argv[3])
CASE_DIR = CASE.parent

checks = 0
failures = []


def ok(name, cond, detail=""):
    global checks
    checks += 1
    if cond:
        print("ok:  ", name)
    else:
        msg = name + (" | " + detail if detail else "")
        print("FAIL:", msg)
        failures.append(msg)


def relerr(a, b):
    return abs(a - b) / max(abs(a), abs(b), 1e-300)


def run(path):
    out = subprocess.run([EXE, str(path)], capture_output=True, text=True)
    return out.returncode, out.stdout + out.stderr


def parse(text):
    frames = []
    cur = None
    for line in text.splitlines():
        m = re.match(r"\[chflow\] t (\S+) vm (\S+) dp (\S+)", line)
        if m:
            if cur is not None:
                frames.append(cur)
            cur = {"t": float(m.group(1)), "vm": float(m.group(2))}
            continue
        if cur is None:
            continue
        m = re.match(r"\[chflow\] slugstat count (\d+) first (\S+)"
                     r" last (\S+) period (\S+) length (\S+) freq (\S+)",
                     line)
        if m:
            cur["slug"] = {"count": int(m.group(1)),
                           "first": float(m.group(2)),
                           "last": float(m.group(3)),
                           "period": float(m.group(4)),
                           "length": float(m.group(5)),
                           "freq": float(m.group(6))}
    if cur is not None:
        frames.append(cur)
    return frames


def scal(block, key):
    return float(re.search(r"\b" + key + r"\s+([-+0-9.eE]+)", block).group(1))


def main():
    TMP.mkdir(parents=True, exist_ok=True)
    base = CASE.read_text()
    src = "\n".join(l.split("//")[0] for l in base.splitlines())
    ss = re.search(r"slugStats\s*\{(.*?)\n\}", src, re.S).group(1)
    period = scal(ss, "period")
    vel = scal(ss, "velocity")
    probe = scal(ss, "probe")
    dt = scal(re.search(r"time\s*\{(.*?)\}", src, re.S).group(1), "dt")

    # ---- 1. the statistics arm --------------------------------------------
    rc, out = run(CASE)
    ok("statistics arm exits 0", rc == 0, f"rc={rc}")
    fr = parse(out)
    ok("every frame reports a slugstat line",
       len(fr) > 2 and all("slug" in f for f in fr))

    # replicate the kernel's detection on its own accumulated clock
    worstC = 0
    worstP = 0.0
    t = 0.0
    nxt = probe / vel
    count = 0
    first = 0.0
    last = 0.0
    for k, f in enumerate(fr):
        if k > 0:
            t += dt
        while t >= nxt:
            if count == 0:
                first = t
            last = t
            count += 1
            nxt += period
        worstC = max(worstC, abs(f["slug"]["count"] - count))
        if count >= 2:
            p = (last - first) / (count - 1)
            worstP = max(worstP, relerr(f["slug"]["period"], p))
    ok("count matches the replicated detection (worst diff %d)" % worstC,
       worstC == 0)
    ok("measured period matches the replicated one (worst %.3g)" % worstP,
       worstP < 1e-12)

    # the analytical closed forms
    worstA = 0.0
    for f in fr:
        s = f["slug"]
        if s["count"] >= 2:
            worstA = max(worstA, relerr(s["period"], period))
            worstA = max(worstA, relerr(s["length"], vel * period))
            worstA = max(worstA, relerr(s["freq"], 1.0 / period))
    ok("period/length/freq match the analytical closed forms (worst %.3g)"
       % worstA, worstA < 1e-12)

    # the first arrival is exactly at t = probe/velocity
    firstFrame = next(f for f in fr if f["slug"]["count"] > 0)
    ok("first arrival at t == probe/velocity = %.3g s (got %.3g)"
       % (probe / vel, firstFrame["slug"]["first"]),
       relerr(firstFrame["slug"]["first"], probe / vel) < 1e-12)

    # ---- 2. the passive twin ----------------------------------------------
    rc, outp = run(CASE_DIR / "casePassive.dict")
    ok("passive twin exits 0", rc == 0, f"rc={rc}")
    ok("undeclared slugStats prints no slugstat line",
       "slugstat" not in outp)
    ok("declared slugStats hydraulics are byte-identical to the twin",
       "\n".join(l for l in out.splitlines() if "slugstat" not in l)
       == "\n".join(l for l in outp.splitlines() if "slugstat" not in l))

    # ---- 3. loud refusals --------------------------------------------------
    def variant(tag, new, old):
        txt = base.replace(old, new)
        q = TMP / ("case_reject_" + tag + ".dict")
        q.write_text(txt)
        rc, out = run(q)
        ok("refuses " + tag, rc != 0 and "error" in out.lower(),
           out.splitlines()[-1] if out else "no output")

    variant("zeroPeriod", "period 0;", "period 10;")
    variant("negativePeriod", "period -10;", "period 10;")
    variant("zeroVelocity", "velocity 0;", "velocity 2.0;")
    variant("negativeProbe", "probe -1;", "probe 100;")
    variant("unknownKey", "    packingX 1;\n", "    period 10;\n")

    net = TMP / "case_reject_networkRow.dict"
    net.write_text("time { start 0; dt 0.1; endTime 0.1; reportEvery 1; }\n"
                   "network { pipes {} }\n"
                   "slugStats { period 10; velocity 2.0; probe 100; }\n")
    rc, out = run(net)
    ok("refuses slugStatsOnNetworkRow",
       rc != 0 and "serial-row feature" in out,
       out.splitlines()[-1] if out else "no output")

    print()
    print("checks:", checks, "failures:", len(failures))
    if failures:
        for f in failures:
            print("FAILED:", f)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
