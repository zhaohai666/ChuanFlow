#!/usr/bin/env python3
"""5.655 (P1-1): transient multi-fluid zone composition tracking readout
(cross-zone mixing, interface front, pipe inventory). usage:
check_zone_tracking.py <twofluid> <twoFluidFluidZones.dict> <twoFluidComposition.dict>"""
import os, re, shutil, subprocess, sys, tempfile
BIN, ZCASE, NCASE = map(os.path.abspath, sys.argv[1:4])
BASE = open(ZCASE).read()
NOZONE = open(NCASE).read()
F = r"[-+]?(?:[0-9]*\.?[0-9]+)(?:[eE][-+]?[0-9]+)?"
fails = []; checks = 0; refused = 0

def check(name, cond, detail=""):
    global checks
    checks += 1
    print(f"{'ok:  ' if cond else 'FAIL:'} {name} {detail}")
    if not cond: fails.append(name)

def run(text):
    d = tempfile.mkdtemp()
    try:
        p = os.path.join(d, "case.dict"); open(p, "w").write(text)
        r = subprocess.run([BIN, p], capture_output=True, text=True, cwd=d, timeout=90)
        return r.returncode, r.stdout + r.stderr
    finally:
        shutil.rmtree(d)

rc, out = run(BASE)
check("baseline without zoneTracking unchanged", rc == 0 and "zoneTracking" not in out, f"rc={rc}")

rc, out = run(BASE + "\nzoneTracking { threshold 0.05; }\n")
lines = [l for l in out.splitlines() if "zoneTracking mixMean" in l]
zl = [l for l in out.splitlines() if "zoneTracking zone " in l]
check("zoneTracking run succeeds", rc == 0 and len(lines) >= 2, f"rc={rc} frames={len(lines)}")
if lines:
    def parse(line):
        m = re.search(r"mixMean (" + F + ") mixMax (" + F + ") liqInv (" + F + ") gasInv (" + F + ")", line)
        return tuple(map(float, m.groups())) if m else None
    first = parse(lines[0]); last = parse(lines[-1])
    check("initial mix is zero and inventory positive",
          first is not None and abs(first[0]) < 1e-12 and first[2] > 0 and first[3] > 0,
          str(first))
    check("cross-zone mixing grows", last is not None and last[0] > first[0] and last[1] > 0,
          str(last))
    check("pipe liquid+gas inventory retained", last[2] > 0 and last[3] > 0)
check("zone-resolved inventory rows present", len(zl) >= 4 and
      any("zone 0" in l for l in zl) and any("zone 1" in l for l in zl))

# interface front appears once mixing exceeds threshold
check("interface front tracked", any(re.search(r"zone \d+ .* front (" + F + ")", l)
      and float(re.search(r"front (" + F + ")", l).group(1)) >= 0 for l in zl))

for label, txt in [
    ("bad threshold", BASE + "\nzoneTracking { threshold 1.5; }\n"),
    ("zoneTracking without zones", NOZONE + "\nzoneTracking { threshold 0.05; }\n"),
]:
    rc, out = run(txt)
    ok = rc != 0 and "zoneTracking" in out
    check("refuse " + label, ok, f"rc={rc}")
    if ok: refused += 1

print(f"\n{checks} checks, {len(fails)} failed, {refused} refused")
sys.exit(1 if fails else 0)
