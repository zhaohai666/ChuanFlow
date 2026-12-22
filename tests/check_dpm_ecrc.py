#!/usr/bin/env python3
"""Verify 5.578 DPMECRC: E/CRC impact-angle erosion yield on a wall impact.

usage: check_dpm_ecrc.py <chflow-3d-dpm> <dpmECrc/case.dict>

Pure stdlib.  For `erosion{ model eCrc; hardness BH; shapeFactor Fs;
[coefficient C; exponent n;] }` the checker re-derives the E/CRC yield
    theta = atan2(vN, sqrt(Vp^2 - vN^2))
    F(theta) = 5.40 theta - 10.11 theta^2 + 10.93 theta^3
               - 6.33 theta^4 + 1.42 theta^5
    yield = C * BH^(-0.59) * Fs * Vp^n * F(theta)
    eroded = min(massBefore, massBefore * yield)
from the logged impact speed/angle and compares the impact line, mass chain,
wall-end/summary bookkeeping and config log.  Twins cover doubled hardness,
changed shape factor, explicit C/n override, grazing and normal impacts, and
the legacy normal model (no angle/speed suffix).  Malformed blocks are refused.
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


def num1(pattern, text):
    m = re.search(pattern, text)
    if not m:
        raise SystemExit("cannot read number matching %r" % pattern)
    return float(m.group(1))


def parse_cfg(text):
    dpm = block(text, "dpm")
    wi = block(dpm, "wallInteraction")
    ed = block(wi, "erosion")
    cfg = {
        "model": re.search(r"\bmodel\s+(\w+)\s*;", ed).group(1)
                 if re.search(r"\bmodel\s+(\w+)\s*;", ed) else "normal",
        "C": num1(r"\bcoefficient\s+(" + NUM + r")\s*;", ed)
             if re.search(r"\bcoefficient\s+" + NUM + r"\s*;", ed) else
             (2.17e-7 if "eCrc" in ed else None),
        "n": num1(r"\bexponent\s+(" + NUM + r")\s*;", ed)
             if re.search(r"\bexponent\s+" + NUM + r"\s*;", ed) else
             (2.41 if "eCrc" in ed else None),
        "BH": num1(r"\bhardness\s+(" + NUM + r")\s*;", ed)
              if re.search(r"\bhardness\s+" + NUM + r"\s*;", ed) else None,
        "Fs": num1(r"\bshapeFactor\s+(" + NUM + r")\s*;", ed)
              if re.search(r"\bshapeFactor\s+" + NUM + r"\s*;", ed) else None,
        "restitution": num1(r"\brestitution\s+(" + NUM + r")\s*;", wi),
        "vc": num1(r"\bcriticalVelocity\s+(" + NUM + r")\s*;", wi)
              if re.search(r"\bcriticalVelocity\s+" + NUM + r"\s*;", wi) else 0.0,
    }
    return cfg


def angle_f(theta):
    return theta * (5.40 + theta * (-10.11 + theta * (10.93
                    + theta * (-6.33 + theta * 1.42))))


def ecrc_yield(cfg, speed, angle):
    return (cfg["C"] * cfg["BH"] ** (-0.59) * cfg["Fs"]
            * speed ** cfg["n"] * max(0.0, angle_f(angle)))


def parse_out(out):
    cfgm = re.search(
        r"dpm wallInteraction erosion: model eCrc coefficient (" + NUM
        + r") exponent (" + NUM + r") hardness (" + NUM
        + r") shapeFactor (" + NUM + r")", out)
    imps = []
    for line in out.splitlines():
        m = re.search(
            r"dpm wall impact (\d+) step (\d+): wall (\w+) vN (" + NUM
            + r") mass (" + NUM + r") eroded (" + NUM + r") restitution ("
            + NUM + r") outcome (\w+)(?: angle (" + NUM + r") speed ("
            + NUM + r"))?", line)
        if m:
            imps.append({
                "id": int(m.group(1)), "step": int(m.group(2)),
                "wall": m.group(3), "vN": float(m.group(4)),
                "mass": float(m.group(5)), "eroded": float(m.group(6)),
                "rest": float(m.group(7)), "outcome": m.group(8),
                "angle": float(m.group(9)) if m.group(9) else None,
                "speed": float(m.group(10)) if m.group(10) else None,
            })
    ends = []
    for line in out.splitlines():
        m = re.search(
            r"dpm wall end (\d+): status (\w+) hits (\d+) mass (" + NUM
            + r") eroded (" + NUM + r")", line)
        if m:
            ends.append({"id": int(m.group(1)), "status": m.group(2),
                         "hits": int(m.group(3)), "mass": float(m.group(4)),
                         "eroded": float(m.group(5))})
    sm = re.search(
        r"dpm wallInteraction summary: impacts (\d+) deposited (\d+)"
        r" erodedParticles (\d+) depositedMass (" + NUM + r") erodedMass ("
        + NUM + r")", out)
    summ = None
    if sm:
        summ = {"impacts": int(sm.group(1)), "deposited": int(sm.group(2)),
                "erodedParticles": int(sm.group(3)),
                "depositedMass": float(sm.group(4)),
                "erodedMass": float(sm.group(5))}
    return {"cfglog": cfgm, "imps": imps, "ends": ends, "summary": summ}


def run_case(work, label, text):
    d = os.path.join(work, label)
    os.makedirs(d, exist_ok=True)
    path = os.path.join(d, "case.dict")
    with open(path, "w") as fh:
        fh.write(text)
    r = subprocess.run([EXE, "case.dict"], cwd=d, capture_output=True, text=True)
    return r, r.stdout + r.stderr, d


def verify_arm(work, label, text, expected_vN=None, expected_speed=None,
               expected_angle=None):
    cfg = parse_cfg(text)
    r, out, d = run_case(work, label, text)
    check(label + " runs", r.returncode == 0, out[-400:])
    if r.returncode != 0:
        return None
    p = parse_out(out)
    check(label + " one impact", len(p["imps"]) == 1, str(len(p["imps"])))
    if not p["imps"]:
        return None
    imp = p["imps"][0]
    check(label + " outcome stick", imp["outcome"] == "stick", imp["outcome"])
    check(label + " wall ymin", imp["wall"] == "ymin", imp["wall"])
    if cfg["model"] == "eCrc":
        check(label + " has angle/speed", imp["angle"] is not None
              and imp["speed"] is not None)
    else:
        check(label + " no angle/speed", imp["angle"] is None
              and imp["speed"] is None)
    if expected_vN is not None:
        close(label + " impact vN", imp["vN"], expected_vN, 1e-7, 1e-12)
    if expected_speed is not None:
        if imp["speed"] is not None:
            close(label + " impact speed", imp["speed"], expected_speed, 1e-7, 1e-12)
        else:
            check(label + " impact speed present", cfg["model"] != "eCrc")
    if expected_angle is not None:
        if imp["angle"] is not None:
            close(label + " impact angle", imp["angle"], expected_angle, 1e-7, 1e-12)
        else:
            check(label + " impact angle present", cfg["model"] != "eCrc")
    if imp["angle"] is not None and imp["speed"] is not None:
        vN = imp["vN"]
        speed = imp["speed"]
        vTan = math.sqrt(max(0.0, speed * speed - vN * vN))
        close(label + " angle = atan2(vN,vTan)", imp["angle"],
              math.atan2(vN, vTan), 1e-8, 1e-12)
    # config log only for eCrc
    if cfg["model"] == "eCrc":
        check(label + " eCrc config log", p["cfglog"] is not None)
        if p["cfglog"]:
            close(label + " log C", float(p["cfglog"].group(1)), cfg["C"])
            close(label + " log n", float(p["cfglog"].group(2)), cfg["n"])
            close(label + " log BH", float(p["cfglog"].group(3)), cfg["BH"])
            close(label + " log Fs", float(p["cfglog"].group(4)), cfg["Fs"])
    else:
        check(label + " legacy has no eCrc log", p["cfglog"] is None)
        check(label + " legacy has no angle/speed",
              imp["angle"] is None and imp["speed"] is None)
    # yield replay
    m0 = imp["mass"]
    if cfg["model"] == "eCrc":
        yield_ = ecrc_yield(cfg, imp["speed"], imp["angle"])
    else:
        yield_ = cfg["C"] * imp["vN"] ** cfg["n"]
    want = min(m0, m0 * yield_)
    close(label + " eroded yield", imp["eroded"], want, 1e-7, 1e-16)
    # mass chain / end / summary
    close(label + " mass before = launch mass", m0,
          math.pi / 6.0 * 3e-3 ** 3 * 8000.0, 1e-9, 1e-16)
    check(label + " one wall end", len(p["ends"]) == 1, str(len(p["ends"])))
    if p["ends"]:
        e = p["ends"][0]
        check(label + " end status wall", e["status"] == "wall", e["status"])
        check(label + " end hits 1", e["hits"] == 1, str(e["hits"]))
        close(label + " end eroded", e["eroded"], imp["eroded"], 1e-10, 1e-16)
        close(label + " end mass", e["mass"], m0 - imp["eroded"], 1e-10, 1e-16)
    check(label + " summary", p["summary"] is not None)
    if p["summary"]:
        s = p["summary"]
        check(label + " summary impacts 1", s["impacts"] == 1, str(s["impacts"]))
        check(label + " summary no deposit", s["deposited"] == 0)
        check(label + " summary no full erosion", s["erodedParticles"] == 0)
        close(label + " summary erodedMass", s["erodedMass"], imp["eroded"],
              1e-10, 1e-16)
        close(label + " summary depositedMass", s["depositedMass"], 0.0, 0, 1e-16)
    return {"cfg": cfg, "imp": imp, "out": out, "dir": d}


def reject(work, label, text, needle):
    r, out, _ = run_case(work, "rej", text)
    check("reject " + label, r.returncode != 0 and needle in out,
          "rc=%d out=%s" % (r.returncode, out.strip()[-220:]))


def main():
    base_txt = open(CASE).read()
    with tempfile.TemporaryDirectory(prefix="dpmEcrc_") as work:
        vN0, sp0, ang0 = 10.0, math.sqrt(104.0), math.atan2(10.0, 2.0)
        base = verify_arm(work, "base", base_txt, vN0, sp0, ang0)
        if not base:
            raise SystemExit("base arm failed")
        b = base["imp"]

        # doubled hardness: yield scales by 2^-0.59
        h2 = base_txt.replace("hardness    120.0;", "hardness 240.0;", 1)
        ha = verify_arm(work, "hardness240", h2, vN0, sp0, ang0)
        if ha:
            close("hardness240 yield ratio",
                  ha["imp"]["eroded"] / b["eroded"], 2.0 ** -0.59, 1e-7, 1e-14)

        # hemispherical sand shape factor 0.53 vs round 0.2
        fs = base_txt.replace("shapeFactor 0.2;", "shapeFactor 0.53;", 1)
        fa = verify_arm(work, "shape053", fs, vN0, sp0, ang0)
        if fa:
            close("shape053 yield ratio",
                  fa["imp"]["eroded"] / b["eroded"], 0.53 / 0.2, 1e-7, 1e-14)

        # explicit C/n override (C x2, n=2.0)
        ov = base_txt.replace("shapeFactor 0.2;",
                              "shapeFactor 0.2;\n            coefficient 4.34e-7;\n            exponent 2.0;", 1)
        oa = verify_arm(work, "override", ov, vN0, sp0, ang0)
        if oa:
            close("override config C", oa["cfg"]["C"], 4.34e-7, 1e-10, 1e-16)
            close("override config n", oa["cfg"]["n"], 2.0, 1e-10, 1e-16)

        # grazing impact: (10, -0.1, 0), start near the wall
        graze = base_txt.replace("point (0.05 0.02 0.05);",
                                 "point (0.05 0.003 0.05);", 1)
        graze = graze.replace("velocity (2 -10 0);", "velocity (10 -0.1 0);", 1)
        graze = graze.replace("maxSteps 100;", "maxSteps 500;", 1)
        ga = verify_arm(work, "grazing", graze, 0.1, math.sqrt(100.01),
                        math.atan2(0.1, 10.0))
        if ga:
            check("grazing angle small", ga["imp"]["angle"] < 0.02,
                  str(ga["imp"]["angle"]))
            check("grazing erodes much less than base",
                  ga["imp"]["eroded"] < 0.1 * b["eroded"])

        # normal impact: (0, -10, 0)
        norm = base_txt.replace("velocity (2 -10 0);", "velocity (0 -10 0);", 1)
        na = verify_arm(work, "normal", norm, 10.0, 10.0, math.pi / 2.0)
        if na:
            close("normal angle F(pi/2)=0.9413524274", angle_f(math.pi / 2.0),
                  0.941352427418364, 1e-12, 1e-15)

        # legacy normal model twin: coefficient 0.05, exponent 2.0
        legacy = base_txt
        legacy = re.sub(r"erosion\s*\{[\s\S]*?\n        \}",
                        "erosion\n        {\n            coefficient 0.005;\n            exponent 2.0;\n        }",
                        legacy, count=1)
        la = verify_arm(work, "legacy", legacy, vN0, sp0, ang0)
        if la:
            check("legacy model", la["cfg"]["model"] == "normal")

        # refusals
        reject(work, "unknown erosion model",
               base_txt.replace("model       eCrc;", "model kOmega;", 1),
               "erosion model 'kOmega' is unknown")
        reject(work, "unknown erosion key",
               base_txt.replace("shapeFactor 0.2;",
                                "shapeFactor 0.2;\n            bogus 1;", 1),
               "erosion declares unknown key 'bogus'")
        reject(work, "normal with hardness",
               re.sub(r"erosion\s*\{[\s\S]*?\n        \}",
                      "erosion { coefficient 0.05; exponent 2.0; hardness 120; }",
                      base_txt, count=1),
               "hardness/shapeFactor are only valid for model eCrc")
        reject(work, "eCrc missing hardness",
               base_txt.replace("hardness    120.0;", "", 1),
               "erosion eCrc needs hardness")
        reject(work, "eCrc missing shapeFactor",
               base_txt.replace("shapeFactor 0.2;", "", 1),
               "erosion eCrc needs shapeFactor")
        reject(work, "eCrc zero hardness",
               base_txt.replace("hardness    120.0;", "hardness 0;", 1),
               "erosion eCrc hardness must be finite and positive")
        reject(work, "eCrc negative shapeFactor",
               base_txt.replace("shapeFactor 0.2;", "shapeFactor -0.2;", 1),
               "erosion eCrc shapeFactor must be finite and positive")
        reject(work, "eCrc negative coefficient",
               base_txt.replace("shapeFactor 0.2;",
                                "shapeFactor 0.2;\n            coefficient -1;", 1),
               "erosion coefficient must be finite and nonnegative")
        reject(work, "eCrc zero exponent",
               base_txt.replace("shapeFactor 0.2;",
                                "shapeFactor 0.2;\n            exponent 0;", 1),
               "erosion exponent must be finite and positive")
        reject(work, "normal missing coefficient",
               re.sub(r"erosion\s*\{[\s\S]*?\n        \}",
                      "erosion { exponent 2.0; }", base_txt, count=1),
               "erosion needs coefficient")
        reject(work, "normal missing exponent",
               re.sub(r"erosion\s*\{[\s\S]*?\n        \}",
                      "erosion { coefficient 0.05; }", base_txt, count=1),
               "erosion needs exponent")

    if fails:
        print("%d/%d checks failed" % (len(fails), total))
        for f in fails:
            print("  FAIL:", f)
        raise SystemExit(1)
    print("OK: %d checks passed" % total)


if __name__ == "__main__":
    main()
