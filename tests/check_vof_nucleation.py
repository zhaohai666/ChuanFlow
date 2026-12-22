#!/usr/bin/env python3
"""Verify 5.576 VOFNUC: Hsu active-cavity nucleate boiling heat flux.

usage: check_vof_nucleation.py <chflow-vof> <base.dict>

Pure stdlib.  For a saturated wall the Hsu criterion bounds the active cavity
radii [rcMin, rcMax] at the declared wall superheat and thermal boundary layer;
a declared cavity inside the band activates every declared site, each site
carrying a Fritz departure bubble at the Zuber frequency, so
q'' = siteDensity * (pi/6) Dd^3 * rhoVapour * latentHeat * f.  The checker
re-derives the Hsu band, Fritz diameter, Zuber frequency and heat flux in
Python, verifies the wall boiling mDot/alpha update and log bookkeeping,
exercises site-density/heat-flux scaling, inactive-cavity and negative-
discriminant zero-flux arms, a superheat-band and contact-angle twin, the
legacy prescribed-heatFlux twin, and loud refusals of malformed blocks.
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
BASE = os.path.abspath(sys.argv[2])
NUM = r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?"

fails = []
total = 0


def check(name, ok, detail=""):
    global total
    total += 1
    if not ok:
        fails.append(("%s %s" % (name, detail)).strip())


def close(name, got, want, rtol=1e-9, atol=1e-14):
    ok = abs(got - want) <= atol + rtol * abs(want)
    check(name, ok, "got %.12g want %.12g" % (got, want))


def read_file(path):
    with open(path) as fh:
        return fh.read()


def strip_comments(txt):
    return "\n".join(re.sub(r"//.*", "", line) for line in txt.splitlines())


def extract_block(txt, key):
    m = re.search(r"\b" + re.escape(key) + r"\s*\{", txt)
    if not m:
        raise SystemExit("missing %s{} block" % key)
    depth, i = 1, m.end()
    while i < len(txt) and depth:
        if txt[i] == "{":
            depth += 1
        elif txt[i] == "}":
            depth -= 1
        i += 1
    if depth:
        raise SystemExit("unbalanced %s{} block" % key)
    return txt[m.end():i - 1]


def remove_block(txt, key):
    m = re.search(r"\b" + re.escape(key) + r"\s*\{", txt)
    if not m:
        raise SystemExit("missing %s{} block" % key)
    depth, i = 1, m.end()
    while i < len(txt) and depth:
        if txt[i] == "{":
            depth += 1
        elif txt[i] == "}":
            depth -= 1
        i += 1
    return txt[:m.start()] + txt[i:]


def case_geometry(txt):
    blocks = extract_block(txt, "block")
    lo = [float(v) for v in re.search(r"min\s*\(([^)]*)\)", blocks).group(1).split()]
    hi = [float(v) for v in re.search(r"max\s*\(([^)]*)\)", blocks).group(1).split()]
    cells = [int(v) for v in re.search(r"cells\s*\(([^)]*)\)", blocks).group(1).split()]
    dx = [(hi[i] - lo[i]) / cells[i] for i in range(3)]
    vol = dx[0] * dx[1] * dx[2]
    return lo, hi, cells, dx, vol


def read_vtu(path):
    txt = read_file(path)
    arrays = {}
    for m in re.finditer(r"<DataArray([^>]*)>(.*?)</DataArray>", txt, re.S):
        name = re.search(r'Name="([^"]+)"', m.group(1))
        if name:
            arrays[name.group(1)] = [float(v) for v in m.group(2).split()]
    head = re.search(
        r'<DataArray type="Float64" NumberOfComponents="3" format="ascii">\s*(.*?)</DataArray>',
        txt, re.S)
    pts = [float(v) for v in head.group(1).split()]
    points = list(zip(pts[0::3], pts[1::3], pts[2::3]))
    conn = [int(v) for v in arrays["connectivity"]]
    off = [int(v) for v in arrays["offsets"]]
    centres, s = [], 0
    for o in off:
        cl = [points[v] for v in conn[s:o]]
        s = o
        centres.append(tuple(sum(q[i] for q in cl) / len(cl) for i in range(3)))
    nf = len(centres)
    fields = {}
    skip = ("connectivity", "offsets", "types", "faces")
    for name, v in arrays.items():
        if name in skip or len(v) % nf:
            continue
        if len(v) == nf:
            fields[name] = list(v)
        else:
            k = len(v) // nf
            fields[name] = [tuple(v[i * k:(i + 1) * k]) for i in range(nf)]
    return centres, fields


def run_case(work, sub, text):
    d = os.path.join(work, sub)
    os.makedirs(d, exist_ok=True)
    with open(os.path.join(d, "case.dict"), "w") as fh:
        fh.write(text)
    proc = subprocess.run([EXE, "case.dict"], cwd=d, capture_output=True, text=True)
    return proc, proc.stdout + proc.stderr, d


def reject(work, label, text, needle):
    p, out, _ = run_case(work, "rej", text)
    check("reject " + label, p.returncode != 0 and needle in out,
          "rc=%d out=%s" % (p.returncode, out.strip()[:240]))


def num1(pattern, text):
    m = re.search(pattern, text)
    if not m:
        raise SystemExit("cannot read number matching %r" % pattern)
    return float(m.group(1))


def parse_params(txt):
    pc = strip_comments(extract_block(txt, "phaseChange"))
    nuc = strip_comments(extract_block(txt, "nucleation"))
    p = {
        "L": num1(r"latentHeat\s+(" + NUM + r")\s*;", pc),
        "rhoL": num1(r"rhoLiquid\s+(" + NUM + r")\s*;", pc),
        "rhoV": num1(r"rhoVapour\s+(" + NUM + r")\s*;", pc),
        "Tsat": num1(r"\bTsat\s+(" + NUM + r")\s*;", pc),
        "dTw": num1(r"wallSuperheat\s+(" + NUM + r")\s*;", nuc),
        "thetaDeg": num1(r"contactAngle\s+(" + NUM + r")\s*;", nuc),
        "rc": num1(r"cavityRadius\s+(" + NUM + r")\s*;", nuc),
        "nSite": num1(r"siteDensity\s+(" + NUM + r")\s*;", nuc),
        "delta": num1(r"thermalBoundaryLayer\s+(" + NUM + r")\s*;", nuc),
        "sigma": num1(r"surfaceTension\s+(" + NUM + r")\s*;", nuc),
        "g": num1(r"\bgravity\s+(" + NUM + r")\s*;", nuc)
             if re.search(r"\bgravity\s+" + NUM + r"\s*;", nuc) else 9.81,
    }
    return p


def rederive(p):
    pi = math.pi
    theta = math.radians(p["thetaDeg"])
    c1 = 1.0 + math.cos(theta)
    disc = 1.0 - 8.0 * p["sigma"] * p["Tsat"] * c1 / (
        p["dTw"] * p["delta"] * p["L"] * p["rhoV"])
    drho = p["rhoL"] - p["rhoV"]
    Dd = 0.0208 * p["thetaDeg"] * math.sqrt(p["sigma"] / (p["g"] * drho))
    f = 0.59 * (p["sigma"] * p["g"] * drho / (p["rhoL"] ** 2)) ** 0.25 / Dd
    if disc <= 0:
        return {"active": 0, "disc": disc, "rcMin": 0.0, "rcMax": 0.0,
                "Dd": Dd, "f": f, "q": 0.0}
    root = math.sqrt(disc)
    pref = p["delta"] * math.sin(theta) / (2.0 * c1)
    rcMin = pref * (1.0 - root)
    rcMax = pref * (1.0 + root)
    active = 1 if rcMin <= p["rc"] <= rcMax else 0
    q = 0.0
    if active:
        q = p["nSite"] * (pi * Dd ** 3 / 6.0) * p["rhoV"] * p["L"] * f
    return {"active": active, "disc": disc, "rcMin": rcMin, "rcMax": rcMax,
            "Dd": Dd, "f": f, "q": q}


def parse_nuc_log(out):
    m = re.search(
        r"vof phaseChange nucleation: active (\d+) discriminant (" + NUM + r")"
        r" rcMin (" + NUM + r") rcMax (" + NUM + r")"
        r" departureDiameter (" + NUM + r") departureFrequency (" + NUM + r")"
        r" heatFlux (" + NUM + r")", out)
    if not m:
        return None
    return {"active": int(m.group(1)), "disc": float(m.group(2)),
            "rcMin": float(m.group(3)), "rcMax": float(m.group(4)),
            "Dd": float(m.group(5)), "f": float(m.group(6)),
            "q": float(m.group(7))}


def verify_log(label, log, want):
    check(label + " nucleation log line", log is not None)
    if log is None:
        return
    check(label + " active", log["active"] == want["active"],
          "got %d want %d" % (log["active"], want["active"]))
    close(label + " discriminant", log["disc"], want["disc"], 1e-9, 1e-14)
    close(label + " rcMin", log["rcMin"], want["rcMin"], 1e-9, 1e-16)
    close(label + " rcMax", log["rcMax"], want["rcMax"], 1e-9, 1e-16)
    close(label + " departureDiameter", log["Dd"], want["Dd"], 1e-9, 1e-16)
    close(label + " departureFrequency", log["f"], want["f"], 1e-9, 1e-16)
    close(label + " heatFlux", log["q"], want["q"], 1e-9, 1e-12)


def verify_boiling_arm(work, label, txt, active_expect=None):
    lo, hi, cells, dx, vol = case_geometry(txt)
    has_nuc = re.search(r"\bnucleation\s*\{", txt) is not None
    if has_nuc:
        p = parse_params(txt)
        want = rederive(p)
    else:
        pc = strip_comments(extract_block(txt, "phaseChange"))
        p = {
            "L": num1(r"latentHeat\s+(" + NUM + r")\s*;", pc),
            "rhoL": num1(r"rhoLiquid\s+(" + NUM + r")\s*;", pc),
            "rhoV": num1(r"rhoVapour\s+(" + NUM + r")\s*;", pc),
        }
        want = {"q": num1(r"heatFlux\s+(" + NUM + r")\s*;", pc),
                "active": 1}
    dt = num1(r"\bdt\s+(" + NUM + r")\s*;",
              strip_comments(extract_block(txt, "time")))
    proc, out, d = run_case(work, label.replace(" ", "_"), txt)
    check(label + " runs", proc.returncode == 0, out[-500:])
    if proc.returncode != 0:
        return None
    if has_nuc:
        if active_expect is not None:
            check(label + " expected active", want["active"] == active_expect,
                  "self-consistency got %d want %d" % (want["active"], active_expect))
        verify_log(label, parse_nuc_log(out), want)
    else:
        check(label + " has no nucleation log",
              "vof phaseChange nucleation:" not in out)
    check(label + " main boiling log", "vof phaseChange: model boiling" in out)
    centres, f0 = read_vtu(os.path.join(d, "initial_vof_phase_nuc.vtu"))
    _, f1 = read_vtu(os.path.join(d, "out_vof_phase_nuc.vtu"))
    n = len(centres)
    check(label + " mDot written", "mDot" in f1)
    check(label + " no T/grad field", "T" not in f1 and "gradAlphaPhase" not in f1)
    if "mDot" not in f1:
        return None
    a0, a1, mDot = f0["alpha"], f1["alpha"], f1["mDot"]
    dy = dx[1]
    L = p["L"]
    rhoL = p["rhoL"]
    q = want["q"]
    cap = dt / rhoL
    worst = 0.0
    bottom_cells = 0
    for i, c in enumerate(centres):
        is_bottom = abs(c[1] - (lo[1] + 0.5 * dy)) < 1e-9
        if is_bottom:
            bottom_cells += 1
            raw = a0[i] * q / (dy * L)
            expected = min(raw, max(a0[i], 0.0) / cap) if a0[i] > 0 else 0.0
        else:
            expected = 0.0
        worst = max(worst, abs(mDot[i] - expected))
        if not is_bottom:
            check(label + " off-wall mDot zero %d" % i, abs(mDot[i]) <= 1e-30)
    check(label + " bottom row 16 cells", bottom_cells == cells[0],
          str(bottom_cells))
    scale = max([abs(x) for x in mDot] + [1e-30])
    check(label + " wall mDot formula", worst <= 1e-10 * scale + 1e-20,
          "worst %.6g" % worst)
    worst_a = 0.0
    for i in range(n):
        expected = min(1.0, max(0.0, a0[i] - cap * mDot[i]))
        worst_a = max(worst_a, abs(a1[i] - expected))
    check(label + " alpha clamped update", worst_a <= 1e-11 + 1e-14,
          "worst %.6g" % worst_a)
    if want["q"] > 0:
        check(label + " removes liquid", sum(a1) < sum(a0))
    else:
        check(label + " inactive leaves alpha identical", a1 == a0)
    m = re.search(
        r"vof phaseChange t " + NUM + r" totalRate (" + NUM + r")"
        r" transferred (" + NUM + r") expansion (" + NUM + r") cells (\d+)"
        r" limited (\d+)", out)
    check(label + " phaseChange log", m is not None)
    if m:
        rate_sum = sum(mDot[i] * vol for i in range(n))
        close(label + " totalRate = sum(mDot V)", float(m.group(1)), rate_sum,
              1e-10, 1e-16)
        close(label + " transferred = dt*totalRate", float(m.group(2)),
              dt * float(m.group(1)), 1e-11, 1e-16)
        close(label + " expansion", float(m.group(3)),
              dt * float(m.group(1)) * (1.0 / p["rhoV"] - 1.0 / rhoL),
              1e-10, 1e-16)
        close(label + " liquid mass balance", (sum(a0) - sum(a1)) * vol * rhoL,
              float(m.group(2)), 1e-8, 1e-16)
        check(label + " limited 0", int(m.group(5)) == 0, m.group(5))
    return {"params": p, "want": want, "log": parse_nuc_log(out),
            "mDot": mDot, "alpha0": a0, "alpha1": a1, "centres": centres,
            "dx": dx, "vol": vol, "out": out, "dt": dt}


def main():
    txt = strip_comments(read_file(BASE))
    with tempfile.TemporaryDirectory(prefix="vofNuc_") as work:
        # 1) base active cavity arm
        base = verify_boiling_arm(work, "base", txt, active_expect=1)
        check("base has positive heat flux", base is not None and base["want"]["q"] > 0)
        if base:
            # inactive low cavity (below Hsu rcMin)
            low = txt.replace("cavityRadius         1.0e-4;",
                              "cavityRadius         1.0e-7;", 1)
            low_arm = verify_boiling_arm(work, "cavity_low", low, active_expect=0)
            check("low cavity zero heat flux",
                  low_arm is not None and low_arm["want"]["q"] == 0.0)
            # inactive high cavity (above Hsu rcMax)
            high = txt.replace("cavityRadius         1.0e-4;",
                               "cavityRadius         1.0e-2;", 1)
            high_arm = verify_boiling_arm(work, "cavity_high", high, active_expect=0)
            check("high cavity zero heat flux",
                  high_arm is not None and high_arm["want"]["q"] == 0.0)
            # negative Hsu discriminant: no cavity can nucleate
            cold = txt.replace("wallSuperheat        10.0;",
                               "wallSuperheat        0.1;", 1)
            cold_arm = verify_boiling_arm(work, "cold_wall", cold, active_expect=0)
            check("cold wall negative discriminant",
                  cold_arm is not None and cold_arm["want"]["disc"] <= 0.0
                  and cold_arm["want"]["rcMin"] == 0.0
                  and cold_arm["want"]["rcMax"] == 0.0)
            # site-density twin: heat flux and mDot exactly double
            dbl = txt.replace("siteDensity          1.0e6;",
                              "siteDensity          2.0e6;", 1)
            dbl_arm = verify_boiling_arm(work, "site_double", dbl, active_expect=1)
            if dbl_arm and base["log"]:
                close("site density doubles heatFlux", dbl_arm["log"]["q"],
                      2.0 * base["log"]["q"], 1e-10, 1e-12)
                ratio_ok = all(abs(dbl_arm["mDot"][i] - 2.0 * base["mDot"][i])
                               <= 1e-10 * max(abs(base["mDot"][i]), 1e-30)
                               for i in range(len(base["mDot"])))
                check("site density doubles mDot", ratio_ok)
                close("site density leaves rcMin unchanged", dbl_arm["log"]["rcMin"],
                      base["log"]["rcMin"], 1e-10, 1e-16)
            # superheat twin: Hsu band widens, same site flux once active
            hot = txt.replace("wallSuperheat        10.0;",
                              "wallSuperheat        20.0;", 1)
            hot_arm = verify_boiling_arm(work, "hot_wall", hot, active_expect=1)
            if hot_arm and base["log"]:
                check("higher superheat widens Hsu band",
                      hot_arm["log"]["rcMin"] < base["log"]["rcMin"]
                      and hot_arm["log"]["rcMax"] > base["log"]["rcMax"],
                      "hot [%.6g, %.6g] base [%.6g, %.6g]"
                      % (hot_arm["log"]["rcMin"], hot_arm["log"]["rcMax"],
                         base["log"]["rcMin"], base["log"]["rcMax"]))
                close("same site density keeps active heatFlux",
                      hot_arm["log"]["q"], base["log"]["q"], 1e-10, 1e-12)
            # contact-angle twin: Fritz Dd scales with angle, f inversely,
            # so q scales as Dd^2 at fixed active site density
            ang = txt.replace("contactAngle         45.0;",
                              "contactAngle         60.0;", 1)
            ang_arm = verify_boiling_arm(work, "angle_60", ang, active_expect=1)
            if ang_arm and base["log"]:
                close("angle twin Dd ratio", ang_arm["log"]["Dd"] / base["log"]["Dd"],
                      60.0 / 45.0, 1e-9, 1e-12)
                close("angle twin heatFlux ratio",
                      ang_arm["log"]["q"] / base["log"]["q"],
                      (60.0 / 45.0) ** 2, 1e-9, 1e-10)
            # legacy prescribed heatFlux twin: no nucleation log, same formula
            legacy = remove_block(txt, "nucleation")
            legacy = re.sub(r"\bTsat\s+" + NUM + r"\s*;", "", legacy, count=1)
            legacy = legacy.replace("patch      bottom;",
                                    "patch      bottom;\n    heatFlux   5.0e5;", 1)
            larm = verify_boiling_arm(work, "legacy_flux", legacy)
            check("legacy twin ran", larm is not None)

        # 2) refusals
        reject(work, "missing heatFlux and nucleation",
               remove_block(txt, "nucleation").replace("Tsat       373.15;", "", 1),
               "needs heatFlux or nucleation")
        reject(work, "both heatFlux and nucleation",
               txt.replace("patch      bottom;",
                           "patch      bottom;\n    heatFlux   5.0e5;", 1),
               "cannot declare both heatFlux and nucleation")
        reject(work, "missing Tsat",
               txt.replace("Tsat       373.15;", "", 1),
               "nucleation needs Tsat")
        reject(work, "missing wallSuperheat",
               txt.replace("wallSuperheat        10.0;", "", 1),
               "nucleation needs wallSuperheat")
        reject(work, "unknown nucleation key",
               txt.replace("gravity              9.81;", "gravity 9.81;\n        bogus 1;", 1),
               "nucleation declares unknown key 'bogus'")
        reject(work, "zero wallSuperheat",
               txt.replace("wallSuperheat        10.0;", "wallSuperheat 0;", 1),
               "wallSuperheat must be positive")
        reject(work, "contactAngle 180",
               txt.replace("contactAngle         45.0;", "contactAngle 180;", 1),
               "contactAngle must be in (0,180) degrees")
        reject(work, "zero cavityRadius",
               txt.replace("cavityRadius         1.0e-4;", "cavityRadius 0;", 1),
               "cavityRadius must be positive")
        reject(work, "negative siteDensity",
               txt.replace("siteDensity          1.0e6;", "siteDensity -1;", 1),
               "siteDensity must be positive")
        reject(work, "zero thermalBoundaryLayer",
               txt.replace("thermalBoundaryLayer 1.0e-3;",
                           "thermalBoundaryLayer 0;", 1),
               "thermalBoundaryLayer must be positive")
        reject(work, "zero surfaceTension",
               txt.replace("surfaceTension       0.0589;",
                           "surfaceTension 0;", 1),
               "surfaceTension must be positive")
        reject(work, "zero gravity",
               txt.replace("gravity              9.81;", "gravity 0;", 1),
               "gravity must be positive")
        reject(work, "lighter liquid than vapour",
               txt.replace("rhoLiquid  958.0;", "rhoLiquid 0.2;", 1),
               "nucleation needs rhoLiquid > rhoVapour")
        reject(work, "zero heatFlux legacy",
               re.sub(r"nucleation\s*\{[\s\S]*?\n    \}", "heatFlux 0;", txt, count=1),
               "heatFlux must be positive")

    if fails:
        print("%d/%d checks failed" % (len(fails), total))
        for f in fails:
            print("  FAIL:", f)
        raise SystemExit(1)
    print("OK: %d checks passed" % total)


if __name__ == "__main__":
    main()
