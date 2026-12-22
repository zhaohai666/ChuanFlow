#!/usr/bin/env python3
"""Verify 5.571 DPM grey-body radiation inside dpm{ heatTransfer{ radiation{} } }.

usage: check_dpm_radiation.py <chflow-3d-dpm> <caseHeat.dict> <caseEvap.dict>

Pure stdlib. The checker runs the two radiation cases plus non-radiation
twins, and independently re-derives every printed sample from the case text:

  Qrad = emissivity sigma A (ambientT^4 - T^4),  sigma = 5.670374419e-8
  Qdot = h A (Tg - T) + Qrad
  T'   = implicit-Euler root of
         m cp (T' - T)/dt = h A (Tg - T') + eps sigma A (Tamb^4 - T'^4)
  mDot = max(0, h A (Tg - Tsat) + eps sigma A (Tamb^4 - Tsat^4)) / latentHeat
         once the evaporating droplet is at Tsat, else 0
  m' = m - dt mDot,  d' = (6 m'/(pi rho))^(1/3)

The radiation-free twins must keep the standing 5.500 closed-form exponential
temperature update and print neither the radiation log nor the Qrad lines.
"""
import math
import os
import re
import subprocess
import sys
import tempfile

if len(sys.argv) != 4:
    raise SystemExit(__doc__)
EXE = os.path.abspath(sys.argv[1])
CASE_HEAT = os.path.abspath(sys.argv[2])
CASE_EVAP = os.path.abspath(sys.argv[3])
SIGMA = 5.670374419e-8

NUM = r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?"
VEC = r"\(\s*(" + NUM + r")\s+(" + NUM + r")\s+(" + NUM + r")\s*\)"
fails = []
total = 0


def check(name, ok, detail=""):
    global total
    total += 1
    if not ok:
        fails.append(("%s %s" % (name, detail)).strip())


def close(name, got, want, rtol=1e-9, atol=1e-12):
    ok = abs(got - want) <= atol + rtol * abs(want)
    check(name, ok, "got %.12g want %.12g" % (got, want))


def block(text, name):
    m = re.search(r"\b" + re.escape(name) + r"\s*\{", text)
    if not m:
        raise SystemExit("missing %s{} block" % name)
    depth, i = 1, m.end()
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
    depth, i = 1, m.end()
    while i < len(text) and depth:
        if text[i] == "{":
            depth += 1
        elif text[i] == "}":
            depth -= 1
        i += 1
    return text[:m.start()] + text[i:]


def run(work, text, name):
    path = os.path.join(work, name)
    with open(path, "w") as fh:
        fh.write(text)
    r = subprocess.run([EXE, name], cwd=work, capture_output=True, text=True)
    return r, r.stdout + r.stderr


def scalar(text, key):
    m = re.search(r"\b" + key + r"\s+(" + NUM + r")", text)
    if not m:
        raise SystemExit("missing %s" % key)
    return float(m.group(1))


def parse_case(text):
    dpm = block(text, "dpm")
    ht = block(dpm, "heatTransfer")
    rad = block(ht, "radiation")
    st = re.search(r"stream0\s*\{(.*?)\}", dpm, re.S).group(1)
    dt = scalar(dpm, "dt")
    mu = scalar(text, "nu") * scalar(dpm, "carrierRho")
    cfg = dict(dt=dt, mu=mu,
               model=re.search(r"\bmodel\s+(\w+)", ht).group(1),
               carrierT=scalar(ht, "carrierT"),
               particleT=scalar(ht, "particleT"),
               gasK=scalar(ht, "gasK"),
               gasCp=scalar(ht, "gasCp"),
               particleCp=scalar(ht, "particleCp"),
               eps=scalar(rad, "emissivity"),
               ambientT=scalar(rad, "ambientT"),
               rhoP=scalar(st, "density"),
               d0=scalar(st, "diameter"))
    cfg["latentHeat"] = scalar(ht, "latentHeat") if "latentHeat" in ht else 0.0
    cfg["Tsat"] = scalar(ht, "Tsat") if "Tsat" in ht else 0.0
    cfg["mass0"] = cfg["rhoP"] * math.pi * cfg["d0"] ** 3 / 6.0
    return cfg


def samples(out):
    rows = {}
    for line in out.splitlines():
        m = re.search(
            r"dpm heat sample (\d+) (\d+): t (" + NUM + r") x " + VEC
            + r" d (" + NUM + r") mass (" + NUM + r") T (" + NUM + r") Tg ("
            + NUM + r") Re (" + NUM + r") Pr (" + NUM + r") Nu (" + NUM + r")"
            + r" h (" + NUM + r") Qdot (" + NUM + r") mDot (" + NUM + r")", line)
        if m:
            g = [float(m.group(i)) for i in range(3, 17)]
            rows[(int(m.group(1)), int(m.group(2)))] = dict(
                t=g[0], x=tuple(g[1:4]), d=g[4], mass=g[5], T=g[6], Tg=g[7],
                re=g[8], pr=g[9], nu=g[10], h=g[11], qdot=g[12], mdot=g[13],
                qrad=None)
            continue
        m = re.search(r"dpm heat sample (\d+) (\d+): Qrad (" + NUM + r")", line)
        if m:
            key = (int(m.group(1)), int(m.group(2)))
            if key in rows:
                rows[key]["qrad"] = float(m.group(3))
    return rows


def implicit_T(Told, mcp, hA, epsA, Tg, Tamb, dt):
    def f(T):
        return (mcp * (T - Told) / dt - hA * (Tg - T)
                - epsA * (Tamb ** 4 - T ** 4))
    lo, hi = 1.0, max(Told, Tg, Tamb, 1.0) * 2.0 + 100.0
    while f(lo) > 0.0:
        lo *= 0.5
    guard = 0
    while f(hi) < 0.0 and guard < 60:
        hi *= 2.0
        guard += 1
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        if f(mid) > 0.0:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)


def check_sample(cfg, tag, s, rad_on):
    tg = cfg["carrierT"]
    close(tag + " Tg", s["Tg"], tg, 1e-9, 1e-9)
    close(tag + " Pr", s["pr"], cfg["gasCp"] * cfg["mu"] / cfg["gasK"], 1e-9, 1e-9)
    nu = 2.0 + 0.6 * math.sqrt(s["re"]) * s["pr"] ** (1.0 / 3.0)
    close(tag + " Nu", s["nu"], nu, 1e-9, 1e-9)
    close(tag + " h", s["h"], s["nu"] * cfg["gasK"] / s["d"], 1e-9, 1e-9)
    area = math.pi * s["d"] * s["d"]
    qconv = s["h"] * area * (s["Tg"] - s["T"])
    qrad = 0.0
    if rad_on:
        epsA = cfg["eps"] * SIGMA * area
        qrad = epsA * (cfg["ambientT"] ** 4 - s["T"] ** 4)
        check(tag + " Qrad present", s["qrad"] is not None)
        if s["qrad"] is not None:
            close(tag + " Qrad", s["qrad"], qrad, 1e-9, 1e-9)
    else:
        check(tag + " no Qrad line", s["qrad"] is None)
    close(tag + " Qdot", s["qdot"], qconv + qrad, 1e-9, 1e-9)
    want_mdot = 0.0
    if cfg["model"] == "evaporation" and s["T"] >= cfg["Tsat"] - 1e-9:
        qevap = s["h"] * area * (s["Tg"] - cfg["Tsat"])
        if rad_on:
            qevap += cfg["eps"] * SIGMA * area * (cfg["ambientT"] ** 4
                                                  - cfg["Tsat"] ** 4)
        if (rad_on and qevap > 0) or (not rad_on and s["Tg"] > cfg["Tsat"]):
            want_mdot = qevap / cfg["latentHeat"]
    close(tag + " mDot", s["mdot"], want_mdot, 1e-9, 1e-12)
    d_of_m = (6.0 * s["mass"] / (math.pi * cfg["rhoP"])) ** (1.0 / 3.0)
    close(tag + " d(m)", s["d"], d_of_m, 1e-8, 1e-12)


def verify_heat(work, text):
    cfg = parse_case(text)
    p, out = run(work, text, "heat.dict")
    check("heat rad runs", p.returncode == 0, out[-400:])
    if p.returncode != 0:
        return
    check("heat rad config log",
          "dpm heat radiation: emissivity 0.9 ambientT 2000" in out)
    rows = samples(out)
    steps = sorted(k[1] for k in rows if k[0] == 0)
    check("heat rad trace consecutive", len(steps) >= 50
          and steps == list(range(steps[0], steps[0] + len(steps))),
          "steps=%d" % len(steps))
    if not steps:
        return
    for st in steps:
        s = rows[(0, st)]
        check_sample(cfg, "heat rad step %d" % st, s, True)
    # independent implicit replay over every consecutive pair
    worst = 0.0
    for a, b in zip(steps[:-1], steps[1:]):
        s, n = rows[(0, a)], rows[(0, b)]
        area = math.pi * s["d"] ** 2
        hA = s["h"] * area
        epsA = cfg["eps"] * SIGMA * area
        mcp = s["mass"] * cfg["particleCp"]
        want = implicit_T(s["T"], mcp, hA, epsA, s["Tg"],
                          cfg["ambientT"], cfg["dt"])
        close("heat rad T replay step %d" % a, n["T"], want, 1e-8, 1e-7)
        # residual of the implicit balance using the printed T'
        res = mcp * (n["T"] - s["T"]) / cfg["dt"] - hA * (s["Tg"] - n["T"]) \
            - epsA * (cfg["ambientT"] ** 4 - n["T"] ** 4)
        scale = mcp * (n["T"] - s["T"]) / cfg["dt"] + hA * abs(s["Tg"] - n["T"]) \
            + epsA * abs(cfg["ambientT"] ** 4 - n["T"] ** 4)
        worst = max(worst, abs(res) / max(scale, 1e-30))
        close("heat rad d fixed step %d" % a, n["d"], s["d"], 1e-12, 1e-15)
        close("heat rad m fixed step %d" % a, n["mass"], s["mass"], 1e-12, 1e-15)
    check("heat rad implicit residual <=1e-8", worst <= 1e-8, "worst=%.3e" % worst)
    check("heat rad heats up", rows[(0, steps[-1])]["T"] > cfg["particleT"] + 100.0,
          "Tend=%.6f" % rows[(0, steps[-1])]["T"])

    # non-radiation twin: old closed-form exponential, no Qrad/radiation log
    twin = remove_block(text, "radiation")
    p2, out2 = run(work, twin, "heat_norad.dict")
    check("heat no-rad twin runs", p2.returncode == 0, out2[-400:])
    if p2.returncode == 0:
        check("heat no-rad no radiation log", "dpm heat radiation:" not in out2)
        rows2 = samples(out2)
        steps2 = sorted(k[1] for k in rows2 if k[0] == 0)
        check("heat no-rad trace without Qrad",
              len(steps2) == len(steps)
              and all(rows2[(0, x)]["qrad"] is None for x in steps2))
        worst_old = 0.0
        for a, b in zip(steps2[:-1], steps2[1:]):
            s, n = rows2[(0, a)], rows2[(0, b)]
            area = math.pi * s["d"] ** 2
            hA = s["h"] * area
            mcp = s["mass"] * cfg["particleCp"]
            want = s["Tg"] + (s["T"] - s["Tg"]) * math.exp(
                -cfg["dt"] * hA / mcp)
            close("heat no-rad old exponential step %d" % a, n["T"], want,
                  1e-8, 1e-8)
            res = mcp * (n["T"] - s["T"]) / cfg["dt"] - hA * (s["Tg"] - n["T"])
            worst_old = max(worst_old, abs(res) / max(abs(mcp * (n["T"] - s["T"]) / cfg["dt"]), 1e-30))
        check("heat no-rad old law residual <=1e-6", worst_old <= 1e-6,
              "worst=%.3e" % worst_old)
        tend_rad = rows[(0, steps[-1])]["T"]
        tend_norad = rows2[(0, steps2[-1])]["T"]
        check("heat rad shifts final T > 100 K", tend_rad - tend_norad > 100.0,
              "rad=%.6f noRad=%.6f" % (tend_rad, tend_norad))


def verify_evap(work, text):
    cfg = parse_case(text)
    p, out = run(work, text, "evap.dict")
    check("evap rad runs", p.returncode == 0, out[-400:])
    if p.returncode != 0:
        return
    check("evap rad config log",
          "dpm heat radiation: emissivity 0.9 ambientT 1000" in out)
    rows = samples(out)
    steps = sorted(k[1] for k in rows if k[0] == 0)
    check("evap rad trace consecutive", len(steps) >= 5
          and steps == list(range(steps[0], steps[0] + len(steps))),
          "steps=%s" % steps[:6])
    if not steps:
        return
    for st in steps:
        s = rows[(0, st)]
        check_sample(cfg, "evap rad step %d" % st, s, True)
    for a, b in zip(steps[:-1], steps[1:]):
        s, n = rows[(0, a)], rows[(0, b)]
        area = math.pi * s["d"] ** 2
        if s["T"] < cfg["Tsat"] - 1e-9:
            hA = s["h"] * area
            epsA = cfg["eps"] * SIGMA * area
            mcp = s["mass"] * cfg["particleCp"]
            root = implicit_T(s["T"], mcp, hA, epsA, s["Tg"],
                              cfg["ambientT"], cfg["dt"])
            want = min(root, cfg["Tsat"])
            close("evap rad subcooled T step %d" % a, n["T"], want, 1e-8, 1e-7)
            close("evap rad subcooled m step %d" % a, n["mass"], s["mass"], 1e-12, 1e-15)
        else:
            mnext = s["mass"] - cfg["dt"] * s["mdot"]
            if mnext > 0:
                close("evap rad mass step %d" % a, n["mass"], mnext, 1e-9, 1e-14)
                want_d = (6.0 * mnext / (math.pi * cfg["rhoP"])) ** (1.0 / 3.0)
                close("evap rad diameter step %d" % a, n["d"], want_d, 1e-8, 1e-12)
                close("evap rad T at Tsat step %d" % a, n["T"], cfg["Tsat"], 1e-10, 1e-9)
    m_end = re.search(r"dpm heat end 0: status (\w+) t (" + NUM + r") d ("
                      + NUM + r") mass (" + NUM + r") T (" + NUM + r")"
                      + r" evaporated (" + NUM + r")", out)
    check("evap rad end line", m_end is not None)
    if m_end:
        check("evap rad ends evaporated", m_end.group(1) == "evaporated")
        close("evap rad mass zero", float(m_end.group(4)), 0.0, 0.0, 1e-15)
        close("evap rad evaporated=m0", float(m_end.group(6)), cfg["mass0"], 1e-9, 1e-15)
    mm = re.search(r"dpm heat summary: evaporated (\d+) mass (" + NUM
                   + r") particles (\d+)", out)
    check("evap rad summary", mm is not None)
    if mm:
        check("evap rad count", int(mm.group(1)) == 1)
        close("evap rad summary mass", float(mm.group(2)), cfg["mass0"], 1e-9, 1e-15)

    # non-radiation twin: slower evaporation, no Qrad
    twin = remove_block(text, "radiation")
    p2, out2 = run(work, twin, "evap_norad.dict")
    check("evap no-rad twin runs", p2.returncode == 0, out2[-400:])
    if p2.returncode == 0:
        check("evap no-rad no radiation log", "dpm heat radiation:" not in out2)
        rows2 = samples(out2)
        steps2 = sorted(k[1] for k in rows2 if k[0] == 0)
        check("evap no-rad trace no Qrad",
              all(rows2[(0, x)]["qrad"] is None for x in steps2))
        m2 = re.search(r"dpm heat end 0: status (\w+) t (" + NUM + r")", out2)
        m1 = re.search(r"dpm heat end 0: status (\w+) t (" + NUM + r")", out)
        if m1 and m2:
            check("evap rad finishes sooner", float(m1.group(2)) < float(m2.group(2)) - 1e-6,
                  "rad=%.6g noRad=%.6g" % (float(m1.group(2)), float(m2.group(2))))


def verify_refusals(work, text):
    def reject(label, bad, needle):
        check("reject text applied: " + label, bad != text)
        r, o = run(work, bad, "reject.dict")
        check("reject " + label, r.returncode != 0 and needle in o,
              "rc=%d out=%s" % (r.returncode, o[-220:].replace("\n", " ")))

    reject("zero emissivity", text.replace("emissivity 0.9;", "emissivity 0;", 1),
           "emissivity must be in (0, 1]")
    reject("negative emissivity", text.replace("emissivity 0.9;", "emissivity -0.1;", 1),
           "emissivity must be in (0, 1]")
    reject("emissivity above one", text.replace("emissivity 0.9;", "emissivity 1.1;", 1),
           "emissivity must be in (0, 1]")
    reject("nan emissivity", text.replace("emissivity 0.9;", "emissivity nan;", 1),
           "emissivity must be in (0, 1]")
    reject("zero ambientT", text.replace("ambientT   2000.0;", "ambientT   0;", 1),
           "ambientT must be finite and positive")
    reject("negative ambientT", text.replace("ambientT   2000.0;", "ambientT   -10;", 1),
           "ambientT must be finite and positive")
    reject("missing emissivity",
           text.replace("            emissivity 0.9;\n", "", 1),
           "radiation needs emissivity")
    reject("missing ambientT",
           text.replace("            ambientT   2000.0;\n", "", 1),
           "radiation needs ambientT")
    reject("unknown radiation key",
           text.replace("            ambientT   2000.0;",
                        "            ambientT   2000.0;\n            sigma 1;", 1),
           "radiation declares unknown key 'sigma'")
    reject("radiation outside heatTransfer",
           text.replace("dpm\n{", "dpm\n{\n    radiation { emissivity 0.5; ambientT 300; }", 1),
           "radiation{} belongs inside heatTransfer{}")


def main():
    heat = open(CASE_HEAT).read()
    evap = open(CASE_EVAP).read()
    with tempfile.TemporaryDirectory() as work:
        verify_heat(work, heat)
        verify_evap(work, evap)
        verify_refusals(work, heat)
    if fails:
        print("dpm radiation FAILED %d of %d checks:" % (len(fails), total))
        for f in fails[:30]:
            print("  -", f)
        sys.exit(1)
    print("dpm radiation OK: %d checks -- grey-body Qrad/implicit T/evap "
          "replay, radiation-free twins keep 5.500 law, 10 refusals" % total)


main()
