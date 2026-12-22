#!/usr/bin/env python3
"""Verify 5.573 DPMWALL: wall restitution, deposition threshold and erosion.

usage: check_dpm_wall.py <chflow-3d-dpm> <dpmWall/case.dict>

Pure stdlib.  Per impact the packed block declares
    vN = max(0, -u.n_in),  n_in pointing into the fluid,
    vN < criticalVelocity       -> deposited (sticks, status wall),
    otherwise yield = coeff * vN^exp, eroded = min(m, m*yield),
    restitution e > 0           -> rebound, e == 0 -> stick,
and a particle whose mass reaches zero becomes status eroded.  The checker
replays every impact's classification/eroded mass, the mass chain for each
particle, the wall-end lines and the summary totals, checks a full-erosion
twin and a zero-restitution stick twin, keeps the wallInteraction-free deck
on the legacy wall path, and refuses malformed blocks.
"""
import math
import os
import re
import subprocess
import sys
import tempfile

if len(sys.argv) != 3:
    raise SystemExit(__doc__)
EXE = os.path.abspath(sys.argv[1])
CASE = os.path.abspath(sys.argv[2])
NUM = r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?"
fails = []
total = 0


def check(name, ok, detail=""):
    global total
    total += 1
    if not ok:
        fails.append(("%s %s" % (name, detail)).strip())


def close(name, got, want, rtol=1e-8, atol=1e-14):
    check(name, abs(got - want) <= atol + rtol * abs(want),
          "got %.12g want %.12g" % (got, want))


def block(text, name):
    m = re.search(r"\b" + re.escape(name) + r"\s*\{", text)
    if not m:
        raise SystemExit("missing %s{} block" % name)
    i, depth = m.end(), 1
    while i < len(text) and depth:
        if text[i] == "{":
            depth += 1
        elif text[i] == "}":
            depth -= 1
        i += 1
    return text[m.end():i - 1]


def remove_block(text, name):
    m = re.search(r"\b" + re.escape(name) + r"\s*\{", text)
    if not m:
        raise SystemExit("missing %s{} block" % name)
    i, depth = m.end(), 1
    while i < len(text) and depth:
        if text[i] == "{":
            depth += 1
        elif text[i] == "}":
            depth -= 1
        i += 1
    return text[:m.start()] + text[i:]


def scalar(text, key):
    m = re.search(r"\b" + key + r"\s+(" + NUM + r")", text)
    if not m:
        raise SystemExit("missing " + key)
    return float(m.group(1))


def run(work, text, name):
    path = os.path.join(work, name)
    with open(path, "w") as fh:
        fh.write(text)
    r = subprocess.run([EXE, name], cwd=work, capture_output=True, text=True)
    return r, r.stdout + r.stderr


def parse_cfg(text):
    dpm = block(text, "dpm")
    wi = block(dpm, "wallInteraction")
    er = block(wi, "erosion")
    st0 = re.search(r"stream0\s*\{(.*?)\}", dpm, re.S).group(1)
    return dict(e=scalar(wi, "restitution"),
                vc=scalar(wi, "criticalVelocity"),
                coef=scalar(er, "coefficient"), exp=scalar(er, "exponent"),
                rho=scalar(st0, "density"), d0=scalar(st0, "diameter"))


def parse_impacts(out):
    rows = []
    for line in out.splitlines():
        m = re.search(
            r"dpm wall impact (\d+) step (\d+): wall (\w+) vN (" + NUM
            + r") mass (" + NUM + r") eroded (" + NUM + r") restitution ("
            + NUM + r") outcome (\w+)", line)
        if m:
            rows.append(dict(id=int(m.group(1)), step=int(m.group(2)),
                             wall=m.group(3), vN=float(m.group(4)),
                             mass=float(m.group(5)), eroded=float(m.group(6)),
                             e=float(m.group(7)), outcome=m.group(8)))
    return rows


def parse_ends(out):
    rows = {}
    for line in out.splitlines():
        m = re.search(r"dpm wall end (\d+): status (\w+) hits (\d+) mass ("
                      + NUM + r") eroded (" + NUM + r")", line)
        if m:
            rows[int(m.group(1))] = dict(status=m.group(2),
                                         hits=int(m.group(3)),
                                         mass=float(m.group(4)),
                                         eroded=float(m.group(5)))
    return rows


def parse_summary(out):
    m = re.search(r"dpm wallInteraction summary: impacts (\d+) deposited (\d+)"
                  r" erodedParticles (\d+) depositedMass (" + NUM
                  + r") erodedMass (" + NUM + r")", out)
    if not m:
        return None
    return dict(impacts=int(m.group(1)), deposited=int(m.group(2)),
                erodedParticles=int(m.group(3)), depositedMass=float(m.group(4)),
                erodedMass=float(m.group(5)))


def verify_base(work, text, cfg):
    r, out = run(work, text, "wall.dict")
    check("base runs", r.returncode == 0, out[-400:])
    if r.returncode != 0:
        return
    m0 = cfg["rho"] * math.pi * cfg["d0"] ** 3 / 6.0
    imps = parse_impacts(out)
    check("base has 3 impacts", len(imps) == 3, "n=%d" % len(imps))
    check("base impact ids 0,0,1", [x["id"] for x in imps] == [0, 0, 1],
          str([x["id"] for x in imps]))
    check("base outcomes rebound,deposited,deposited",
          [x["outcome"] for x in imps] == ["rebound", "deposited", "deposited"],
          str([x["outcome"] for x in imps]))
    if len(imps) == 3:
        a, b, c = imps
        check("base first wall ymin", a["wall"] == "ymin" and b["wall"] == "ymin"
              and c["wall"] == "ymin")
        close("base first vN", a["vN"], 0.409597510974, 1e-9, 1e-12)
        close("base first restitution", a["e"], cfg["e"], 1e-12, 1e-15)
        close("base first massBefore=m0", a["mass"], m0, 1e-10, 1e-15)
        want_a = min(a["mass"], a["mass"] * cfg["coef"] * a["vN"] ** cfg["exp"])
        close("base first eroded yield", a["eroded"], want_a, 1e-8, 1e-15)
        check("base first rebounds above vc", a["vN"] >= cfg["vc"]
              and a["outcome"] == "rebound")
        close("base second massBefore", b["mass"], a["mass"] - a["eroded"],
              1e-10, 1e-15)
        check("base second below vc deposited", b["vN"] < cfg["vc"]
              and b["outcome"] == "deposited")
        close("base second eroded 0", b["eroded"], 0.0, 0.0, 1e-15)
        close("base stream1 massBefore=m0", c["mass"], m0, 1e-10, 1e-15)
        check("base stream1 below vc deposited", c["vN"] < cfg["vc"]
              and c["outcome"] == "deposited")
        close("base stream1 eroded 0", c["eroded"], 0.0, 0.0, 1e-15)
    ends = parse_ends(out)
    check("base wall end has 2 particles", len(ends) == 2, str(sorted(ends)))
    if len(ends) == 2 and len(imps) == 3:
        e0, e1 = ends[0], ends[1]
        check("base p0 status wall", e0["status"] == "wall")
        check("base p0 hits 2", e0["hits"] == 2)
        close("base p0 eroded", e0["eroded"], imps[0]["eroded"] + imps[1]["eroded"],
              1e-10, 1e-15)
        close("base p0 mass", e0["mass"], m0 - e0["eroded"], 1e-10, 1e-15)
        check("base p1 status wall", e1["status"] == "wall")
        check("base p1 hits 1", e1["hits"] == 1)
        close("base p1 eroded 0", e1["eroded"], 0.0, 0.0, 1e-15)
        close("base p1 mass m0", e1["mass"], m0, 1e-10, 1e-15)
    sm = parse_summary(out)
    check("base summary", sm is not None)
    if sm and len(imps) == 3:
        check("base summary impacts=3", sm["impacts"] == 3)
        check("base summary deposited=2", sm["deposited"] == 2)
        check("base summary erodedParticles=0", sm["erodedParticles"] == 0)
        close("base summary depositedMass", sm["depositedMass"],
              imps[1]["mass"] + imps[2]["mass"], 1e-10, 1e-15)
        close("base summary erodedMass", sm["erodedMass"], imps[0]["eroded"],
              1e-10, 1e-15)


def verify_erode(work, text, cfg):
    # strong erosion: first stream0 impact yield > 1 -> particle fully eroded
    t = text.replace("coefficient 0.05;", "coefficient 10.0;", 1)
    r, out = run(work, t, "erode.dict")
    check("erode twin runs", r.returncode == 0, out[-400:])
    if r.returncode != 0:
        return
    m0 = cfg["rho"] * math.pi * cfg["d0"] ** 3 / 6.0
    imps = parse_impacts(out)
    check("erode twin impacts 2", len(imps) == 2, "n=%d" % len(imps))
    if len(imps) == 2:
        a, b = imps
        check("erode twin stream0 eroded", a["id"] == 0 and a["outcome"] == "eroded",
              str(a))
        check("erode twin stream1 deposited", b["id"] == 1 and b["outcome"] == "deposited")
        close("erode twin full mass", a["eroded"], a["mass"], 1e-10, 1e-15)
        close("erode twin mass=m0", a["mass"], m0, 1e-10, 1e-15)
    ends = parse_ends(out)
    check("erode twin end statuses", ends.get(0, {}).get("status") == "eroded"
          and ends.get(1, {}).get("status") == "wall")
    if 0 in ends:
        check("erode twin p0 hits 1", ends[0]["hits"] == 1)
        close("erode twin p0 mass 0", ends[0]["mass"], 0.0, 0.0, 1e-15)
        close("erode twin p0 eroded m0", ends[0]["eroded"], m0, 1e-10, 1e-15)
    sm = parse_summary(out)
    check("erode twin summary", sm is not None)
    if sm:
        check("erode twin erodedParticles=1", sm["erodedParticles"] == 1)
        check("erode twin deposited=1", sm["deposited"] == 1)
        close("erode twin summary erodedMass", sm["erodedMass"], m0, 1e-10, 1e-15)


def verify_stick(work, text, cfg):
    # e=0, coefficient=0: stream0 sticks without erosion, stream1 deposits
    t = text.replace("restitution      0.5;", "restitution      0.0;", 1)
    t = t.replace("coefficient 0.05;", "coefficient 0.0;", 1)
    r, out = run(work, t, "stick.dict")
    check("stick twin runs", r.returncode == 0, out[-400:])
    if r.returncode != 0:
        return
    m0 = cfg["rho"] * math.pi * cfg["d0"] ** 3 / 6.0
    imps = parse_impacts(out)
    check("stick twin impacts 2", len(imps) == 2, "n=%d" % len(imps))
    if len(imps) == 2:
        a, b = imps
        check("stick twin stream0 stick", a["id"] == 0 and a["outcome"] == "stick"
              and a["vN"] >= cfg["vc"], str(a))
        close("stick twin no erosion", a["eroded"], 0.0, 0.0, 1e-15)
        check("stick twin stream1 deposited", b["id"] == 1
              and b["outcome"] == "deposited")
    ends = parse_ends(out)
    if 0 in ends:
        check("stick twin p0 hits 1", ends[0]["hits"] == 1)
        close("stick twin p0 mass m0", ends[0]["mass"], m0, 1e-10, 1e-15)
    sm = parse_summary(out)
    if sm:
        check("stick twin summary impacts 2", sm["impacts"] == 2)
        check("stick twin summary deposited 1", sm["deposited"] == 1)
        check("stick twin summary erodedMass 0", sm["erodedMass"] == 0.0)


def verify_legacy(work, text):
    t = remove_block(text, "wallInteraction")
    r, out = run(work, t, "legacy.dict")
    check("legacy twin runs", r.returncode == 0, out[-300:])
    if r.returncode != 0:
        return
    check("legacy no wall lines",
          "dpm wall impact" not in out and "dpm wallInteraction summary" not in out
          and "dpm wall end" not in out)
    check("legacy wall summary 2",
          "dpm summary: particles 2 outlet 0 wall 2 expired 0" in out)


def verify_refusals(work, text):
    def reject(label, bad, needle):
        check("reject text applied: " + label, bad != text)
        r, o = run(work, bad, "reject.dict")
        check("reject " + label, r.returncode != 0 and needle in o,
              "rc=%d out=%s" % (r.returncode, o[-220:].replace("\n", " ")))

    reject("restitution negative", text.replace("restitution      0.5;",
                                                 "restitution      -0.1;", 1),
           "restitution must be in [0, 1]")
    reject("restitution above one", text.replace("restitution      0.5;",
                                                 "restitution      1.1;", 1),
           "restitution must be in [0, 1]")
    reject("restitution nan", text.replace("restitution      0.5;",
                                           "restitution      nan;", 1),
           "restitution must be in [0, 1]")
    reject("missing restitution",
           text.replace("        restitution      0.5;\n", "", 1),
           "wallInteraction needs restitution")
    reject("negative criticalVelocity",
           text.replace("criticalVelocity 0.1;", "criticalVelocity -0.1;", 1),
           "criticalVelocity must be finite and nonnegative")
    reject("unknown wallInteraction key",
           text.replace("        criticalVelocity 0.1;\n",
                        "        criticalVelocity 0.1;\n        bounce 1;\n", 1),
           "wallInteraction declares unknown key 'bounce'")
    reject("erosion coefficient negative",
           text.replace("coefficient 0.05;", "coefficient -1;", 1),
           "erosion coefficient must be finite and nonnegative")
    reject("erosion exponent zero",
           text.replace("exponent    2.0;", "exponent    0;", 1),
           "erosion exponent must be finite and positive")
    reject("erosion exponent nan",
           text.replace("exponent    2.0;", "exponent    nan;", 1),
           "erosion exponent must be finite and positive")
    reject("missing coefficient",
           text.replace("            coefficient 0.05;\n", "", 1),
           "erosion needs coefficient")
    reject("missing exponent",
           text.replace("            exponent    2.0;\n", "", 1),
           "erosion needs exponent")
    reject("unknown erosion key",
           text.replace("            exponent    2.0;",
                        "            exponent    2.0;\n            power 1;", 1),
           "erosion declares unknown key 'power'")
    reject("erosion outside wallInteraction",
           text.replace("dpm\n{", "dpm\n{\n    erosion { coefficient 1; exponent 2; }", 1),
           "erosion{} belongs inside wallInteraction{}")


def main():
    text = open(CASE).read()
    cfg = parse_cfg(text)
    with tempfile.TemporaryDirectory() as work:
        verify_base(work, text, cfg)
        verify_erode(work, text, cfg)
        verify_stick(work, text, cfg)
        verify_legacy(work, text)
        verify_refusals(work, text)
    if fails:
        print("dpm wall FAILED %d of %d checks:" % (len(fails), total))
        for f in fails[:30]:
            print("  -", f)
        sys.exit(1)
    print("dpm wall OK: %d checks -- rebound/erosion/deposition replay, "
          "full-erode + stick twins, legacy path, 13 refusals" % total)


main()
