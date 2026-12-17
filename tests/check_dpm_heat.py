#!/usr/bin/env python3
"""Verify 5.500 DPM heat transfer / evaporation (Ranz-Marshall).

usage: check_dpm_heat.py <chflow-3d-dpm> <dpmHeat/case.dict>

The checker runs the evaporation case, then an independent heating-only twin
and a no-heatTransfer legacy twin, and re-derives every printed number in pure
Python from the case dict and the `dpm heat sample` lines:

  sample    Tg = carrierT + gradient . (x - reference), Pr = gasCp mu / gasK,
            Nu = 2 + 0.6 Re^(1/2) Pr^(1/3), h = Nu gasK / d,
            Qdot = h pi d^2 (Tg - Tp), mDot = h pi d^2 (Tg - Tsat)/latentHeat
            when Tp >= Tsat and Tg > Tsat (else 0), and the current diameter
            d = (6 m / (pi rho_p))^(1/3).
  stepping  every consecutive trace pair: m' = m - dt mDot,
            d' = (6 m'/(pi rho_p))^(1/3), and for a subcooled droplet
            Tp' = min(Tp + dt Qdot/(m cp_p), Tsat), else Tp stays Tsat.
  end       the last partial step exhausts the mass: status evaporated,
            d = 0, m = 0, evaporated == m0 == heat summary total.
  heating   model ranzMarshall keeps d and m fixed and relaxes
            Tp' = Tg + (Tp - Tg) exp(-dt h A/(m cp_p)) exactly.
  legacy    dropping heatTransfer{} prints no `dpm heat` lines and keeps the
            standing `dpm summary` record; malformed blocks are refused.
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
    if depth:
        raise SystemExit("unbalanced %s{} block" % name)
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


def scalar(text, key, default=None):
    m = re.search(r"\b" + re.escape(key) + r"\s+(" + NUM + r")\s*;", text)
    if not m:
        if default is not None:
            return default
        raise SystemExit("missing key " + key)
    return float(m.group(1))


def vec3(m, first):
    return tuple(float(m.group(i)) for i in (first, first + 1, first + 2))


def parse_case(text):
    dpm = block(text, "dpm")
    h = block(dpm, "heatTransfer")
    out = {
        "dt": scalar(dpm, "dt"),
        "maxSteps": int(scalar(dpm, "maxSteps")),
        "reportEvery": int(scalar(dpm, "reportEvery")),
        "traceSteps": int(scalar(dpm, "traceSteps")),
        "rhoF": scalar(dpm, "carrierRho"),
        "mu": scalar(dpm, "carrierRho") * scalar(text, "nu"),
        "model": re.search(r"\bmodel\s+(\w+)\s*;", h).group(1),
        "carrierT": scalar(h, "carrierT"),
        "particleT": scalar(h, "particleT"),
        "gasK": scalar(h, "gasK"),
        "gasCp": scalar(h, "gasCp"),
        "particleCp": scalar(h, "particleCp"),
        "latentHeat": scalar(h, "latentHeat", 0.0),
        "Tsat": scalar(h, "Tsat", 0.0),
    }
    for key, default in (("gradient", (0.0, 0.0, 0.0)),
                         ("reference", (0.0, 0.0, 0.0))):
        m = re.search(r"\b" + key + r"\s+" + VEC, h)
        out[key] = tuple(float(m.group(i)) for i in (1, 2, 3)) if m else default
    st = re.search(r"stream0\s*\{(.*?)\}", dpm, re.S).group(1)
    out["rhoP"] = scalar(st, "density")
    out["d0"] = scalar(st, "diameter")
    out["mass0"] = out["rhoP"] * math.pi * out["d0"] ** 3 / 6.0
    return out


def run(exe, work, text, name):
    path = os.path.join(work, name)
    with open(path, "w") as fh:
        fh.write(text)
    r = subprocess.run([exe, name], cwd=work, capture_output=True, text=True)
    return r, r.stdout + r.stderr


def heat_samples(out):
    rows = {}
    for line in out.splitlines():
        m = re.search(
            r"dpm heat sample (\d+) (\d+): t (" + NUM + r") x " + VEC
            + r" d (" + NUM + r") mass (" + NUM + r") T (" + NUM + r") Tg ("
            + NUM + r") Re (" + NUM + r") Pr (" + NUM + r") Nu (" + NUM + r")"
            + r" h (" + NUM + r") Qdot (" + NUM + r") mDot (" + NUM + r")", line)
        if not m:
            continue
        g = [float(m.group(i)) for i in range(3, 17)]
        rows[(int(m.group(1)), int(m.group(2)))] = dict(
            t=g[0], x=tuple(g[1:4]), d=g[4], mass=g[5], T=g[6], Tg=g[7],
            re=g[8], pr=g[9], nu=g[10], h=g[11], qdot=g[12], mdot=g[13])
    return rows


def heat_launch(out):
    m = re.search(r"dpm heat launch (\d+): T (" + NUM + r") d (" + NUM
                  + r") mass (" + NUM + r")", out)
    if not m:
        return None
    return dict(id=int(m.group(1)), T=float(m.group(2)), d=float(m.group(3)),
                mass=float(m.group(4)))


def heat_end(out):
    m = re.search(r"dpm heat end (\d+): status (\w+) t (" + NUM + r") d ("
                  + NUM + r") mass (" + NUM + r") T (" + NUM + r") evaporated ("
                  + NUM + r")", out)
    if not m:
        return None
    return dict(id=int(m.group(1)), status=m.group(2), t=float(m.group(3)),
                d=float(m.group(4)), mass=float(m.group(5)),
                T=float(m.group(6)), evaporated=float(m.group(7)))


def check_sample_formulas(cfg, key, s, model):
    name = "%s %s" % (key, model)
    tg = cfg["carrierT"] + sum(cfg["gradient"][k] * (s["x"][k] - cfg["reference"][k])
                               for k in range(3))
    close(name + " Tg", s["Tg"], tg, 1e-10, 1e-9)
    close(name + " Pr", s["pr"], cfg["gasCp"] * cfg["mu"] / cfg["gasK"], 1e-11, 1e-12)
    nu = 2.0 + 0.6 * math.sqrt(s["re"]) * s["pr"] ** (1.0 / 3.0)
    close(name + " Nu", s["nu"], nu, 1e-10, 1e-12)
    close(name + " h", s["h"], s["nu"] * cfg["gasK"] / s["d"], 1e-10, 1e-12)
    area = math.pi * s["d"] * s["d"]
    close(name + " Qdot", s["qdot"], s["h"] * area * (s["Tg"] - s["T"]),
          1e-10, 1e-11)
    d_of_m = (6.0 * s["mass"] / (math.pi * cfg["rhoP"])) ** (1.0 / 3.0)
    close(name + " diameter from mass", s["d"], d_of_m, 1e-9, 1e-12)
    want_mdot = 0.0
    if (model == "evaporation" and s["T"] >= cfg["Tsat"]
            and s["Tg"] > cfg["Tsat"]):
        want_mdot = s["h"] * area * (s["Tg"] - cfg["Tsat"]) / cfg["latentHeat"]
    close(name + " mDot", s["mdot"], want_mdot, 1e-10, 1e-14)


def verify_evaporation(work, text, cfg):
    p, out = run(EXE, work, text, "evap.dict")
    check("evaporation runs", p.returncode == 0, out[-500:])
    if p.returncode != 0:
        return
    check("heat config log", "dpm heat: model evaporation" in out)
    ln = heat_launch(out)
    check("heat launch line", ln is not None)
    if ln:
        close("launch T", ln["T"], cfg["particleT"], 1e-12, 1e-14)
        close("launch d", ln["d"], cfg["d0"], 1e-12, 1e-15)
        close("launch mass", ln["mass"], cfg["mass0"], 1e-11, 1e-18)
    rows = heat_samples(out)
    steps = sorted(k[1] for k in rows if k[0] == 0)
    check("evap trace has consecutive steps", len(steps) >= 5
          and steps == list(range(steps[0], steps[0] + len(steps))),
          "steps=%s" % steps[:5])
    if not steps:
        return
    for step in steps:
        s = rows[(0, step)]
        check("evap sample time step %d" % step, abs(s["t"] - step * cfg["dt"]) < 1e-14)
        check_sample_formulas(cfg, "evap step %d" % step, s, "evaporation")
        check("evap T in [T0,Tsat] step %d" % step,
              cfg["particleT"] - 1e-9 <= s["T"] <= cfg["Tsat"] + 1e-9, s["T"])
    for a, b in zip(steps[:-1], steps[1:]):
        sa, sb = rows[(0, a)], rows[(0, b)]
        name = "evap step %d->%d" % (a, b)
        # mass and diameter recurrence
        mnext = sa["mass"] - cfg["dt"] * sa["mdot"]
        close(name + " mass", sb["mass"], mnext, 1e-9, 1e-16)
        close(name + " diameter",
              sb["d"], (6.0 * mnext / (math.pi * cfg["rhoP"])) ** (1.0 / 3.0),
              1e-9, 1e-15)
        # temperature recurrence
        if sa["T"] < cfg["Tsat"] - 1e-12:
            dT = cfg["dt"] * sa["qdot"] / (sa["mass"] * cfg["particleCp"])
            tnext = min(sa["T"] + dT, cfg["Tsat"])
        else:
            tnext = cfg["Tsat"]
        close(name + " T", sb["T"], tnext, 1e-9, 1e-9)
    # end state: the step after the last sample exhausts the remaining mass
    e = heat_end(out)
    check("evap heat end line", e is not None)
    if e:
        check("evap end status", e["status"] == "evaporated", e["status"])
        check("evap end mass zero", e["mass"] == 0.0, e["mass"])
        check("evap end diameter zero", e["d"] == 0.0, e["d"])
        close("evap end temperature Tsat", e["T"], cfg["Tsat"], 1e-12, 1e-12)
        close("evap end evaporated mass = m0", e["evaporated"], cfg["mass0"],
              1e-10, 1e-18)
        last = rows[(0, steps[-1])]
        check("evap final step really exhausts",
              cfg["dt"] * last["mdot"] >= last["mass"] * (1 - 1e-9),
              "dm %.6g mass %.6g" % (cfg["dt"] * last["mdot"], last["mass"]))
        close("evap end age", e["t"], (steps[-1] + 1) * cfg["dt"], 1e-12, 1e-14)
    m = re.search(r"dpm heat summary: evaporated (\d+) mass (" + NUM
                  + r") particles (\d+)", out)
    check("evap heat summary line", m is not None)
    if m:
        check("evap summary evaporated count", int(m.group(1)) == 1)
        close("evap summary mass", float(m.group(2)), cfg["mass0"], 1e-10, 1e-18)
    check("evap legacy summary unchanged",
          re.search(r"dpm summary: particles 1 outlet 0 wall 0 expired 0", out)
          is not None)


def verify_heating(work, text, cfg):
    heat = block(text, "dpm")
    h = block(heat, "heatTransfer")
    twin_h = h.replace("model      evaporation;", "model      ranzMarshall;", 1)
    twin = text.replace(h, twin_h, 1)
    tp, tout = run(EXE, work, twin, "heating.dict")
    check("heating twin runs", tp.returncode in (0, 1) and "vtk: wrote" in tout,
          tout[-500:])
    check("heating model log", "dpm heat: model ranzMarshall" in tout)
    rows = heat_samples(tout)
    steps = sorted(k[1] for k in rows if k[0] == 0)
    want_steps = [s for s in range(cfg["maxSteps"] + 1)
                  if s < cfg["traceSteps"] or s % cfg["reportEvery"] == 0]
    check("heating trace complete", steps == want_steps,
          "steps=%s want=%s" % (steps[:5], want_steps[:5]))
    if not steps:
        return
    for step in steps:
        s = rows[(0, step)]
        check_sample_formulas(cfg, "heat step %d" % step, s, "ranzMarshall")
        close("heating d fixed step %d" % step, s["d"], cfg["d0"], 1e-12, 1e-15)
        close("heating mass fixed step %d" % step, s["mass"], cfg["mass0"],
              1e-11, 1e-18)
        check("heating mDot zero step %d" % step, s["mdot"] == 0.0, s["mdot"])
        check("heating T rising toward Tg step %d" % step,
              s["T"] > cfg["particleT"] - 1e-9 and s["T"] < s["Tg"] + 1e-9, s["T"])
    for a, b in zip(steps[:-1], steps[1:]):
        if b != a + 1:
            continue
        sa, sb = rows[(0, a)], rows[(0, b)]
        mcp = sa["mass"] * cfg["particleCp"]
        decay = math.exp(-cfg["dt"] * sa["h"] * math.pi * sa["d"] ** 2 / mcp)
        want = sa["Tg"] + (sa["T"] - sa["Tg"]) * decay
        close("heating exponential %d->%d" % (a, b), sb["T"], want, 1e-9, 1e-9)
    e = heat_end(tout)
    check("heating heat end line", e is not None)
    if e:
        check("heating end status expired", e["status"] == "expired", e["status"])
        close("heating end evaporated zero", e["evaporated"], 0.0, 0.0, 1e-18)
        close("heating end d fixed", e["d"], cfg["d0"], 1e-12, 1e-15)
        close("heating end mass fixed", e["mass"], cfg["mass0"], 1e-11, 1e-18)
    m = re.search(r"dpm heat summary: evaporated (\d+) mass (" + NUM
                  + r") particles (\d+)", tout)
    check("heating heat summary", m is not None)
    if m:
        check("heating summary no evaporated", int(m.group(1)) == 0)
        close("heating summary mass zero", float(m.group(2)), 0.0, 0.0, 1e-18)


def verify_legacy_and_rejects(work, text):
    legacy = remove_block(text, "heatTransfer")
    lp, lout = run(EXE, work, legacy, "legacy.dict")
    check("legacy runs", lp.returncode in (0, 1) and "vtk: wrote" in lout,
          lout[-500:])
    if "dpm summary: particles 1" in lout:
        check("legacy has no heat logs", "dpm heat" not in lout)
        check("legacy has no heat sample lines", "dpm heat sample" not in lout)
        check("legacy keeps dpm summary",
              "dpm summary: particles 1" in lout)

    def reject(label, text, needle):
        r, o = run(EXE, work, text, "reject.dict")
        check("reject " + label, r.returncode != 0 and needle in o,
              "rc=%d %s" % (r.returncode, o.strip()[-200:]))

    reject("unknown model",
           text.replace("model      evaporation;", "model      boiling;", 1),
           "heatTransfer model 'boiling' is not implemented")
    reject("zero gasK", text.replace("gasK       0.025;", "gasK       0;", 1),
           "gasK must be finite and positive")
    reject("negative gasCp", text.replace("gasCp      1000.0;", "gasCp      -1;", 1),
           "gasCp must be finite and positive")
    reject("zero particleCp",
           text.replace("particleCp 1.0;", "particleCp 0;", 1),
           "particleCp must be finite and positive")
    reject("missing particleCp",
           text.replace("        particleCp 1.0;\n", "", 1),
           "heatTransfer needs particleCp")
    reject("zero carrierT", text.replace("carrierT   2000.0;", "carrierT   0;", 1),
           "carrierT must be finite and positive")
    reject("particleT above Tsat",
           text.replace("particleT  372.0;", "particleT  400.0;", 1),
           "particleT <= Tsat")
    reject("zero latentHeat",
           text.replace("latentHeat 1000.0;", "latentHeat 0;", 1),
           "needs a finite positive latentHeat")
    reject("zero Tsat", text.replace("Tsat       373.0;", "Tsat       0;", 1),
           "needs a finite positive Tsat")
    reject("missing Tsat", text.replace("        Tsat       373.0;\n", "", 1),
           "heatTransfer needs Tsat")
    reject("bad gradient length",
           text.replace("gradient   (0 0 0);", "gradient   (0 0);", 1),
           "needs exactly three components")


def main():
    work = tempfile.mkdtemp(prefix="chflow_dpm_heat_")
    with open(CASE) as fh:
        text = fh.read()
    cfg = parse_case(text)
    verify_evaporation(work, text, cfg)
    verify_heating(work, text, cfg)
    verify_legacy_and_rejects(work, text)
    if fails:
        print("FAILED %d of %d checks:" % (len(fails), total))
        for f in fails[:40]:
            print("  -", f)
        sys.exit(1)
    print("check_dpm_heat: all %d checks passed" % total)


if __name__ == "__main__":
    main()
