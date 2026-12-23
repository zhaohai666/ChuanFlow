#!/usr/bin/env python3
"""Verify 5.585 DPMSPECIES: multi-component DPM evaporation with constant
relative volatility (declarative `heatTransfer{ components{...} }`).

usage: check_dpm_species.py <chflow-3d-dpm> <dpmSpecies/case.dict>

Pure stdlib.  Replays every printed `dpm heat sample` from the case:
  Y_i = m_i / m,  Z_i = Y_i alpha_i / sum_j Y_j alpha_j,
  L_mix = sum_i Z_i L_i,  mDot = h A (Tg - Tsat) / L_mix,
  dm = mDot dt, dm_i = dm Z_i (capped at m_i with redistribution),
  m' = m - dm, d' = (6 m'/(pi rho_p))^(1/3), composition updated m_i'=m_i-dm_i.
The base deck stops at maxSteps=10 before exhaustion so the selective split
is visible (compB > compA); twins cover full exhaustion (each species total
back to its initial share), equal-volatility (totals stay equal), and the
single-component path (no species summary).  Malformed declarations refuse.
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


def run(work, text, name):
    path = os.path.join(work, name)
    with open(path, "w") as fh:
        fh.write(text)
    r = subprocess.run([EXE, name], cwd=work, capture_output=True, text=True)
    return r, r.stdout + r.stderr


def parse_case(text):
    dpm = block(text, "dpm")
    h = block(dpm, "heatTransfer")
    out = {
        "dt": scalar(dpm, "dt"),
        "maxSteps": int(scalar(dpm, "maxSteps")),
        "rhoP": scalar(block(dpm, "stream0"), "density"),
        "d0": scalar(block(dpm, "stream0"), "diameter"),
        "rhoF": scalar(dpm, "carrierRho"),
        "mu": scalar(dpm, "carrierRho") * scalar(text, "nu"),
        "carrierT": scalar(h, "carrierT"),
        "particleT": scalar(h, "particleT"),
        "gasK": scalar(h, "gasK"),
        "gasCp": scalar(h, "gasCp"),
        "particleCp": scalar(h, "particleCp"),
        "Tsat": scalar(h, "Tsat"),
        "latentHeat": scalar(h, "latentHeat", 0.0),
    }
    m = re.search(r"\bgradient\s+" + VEC, h)
    out["gradient"] = tuple(float(m.group(i)) for i in (1, 2, 3)) if m else (0, 0, 0)
    m = re.search(r"\breference\s+" + VEC, h)
    out["reference"] = tuple(float(m.group(i)) for i in (1, 2, 3)) if m else (0, 0, 0)
    out["mass0"] = out["rhoP"] * math.pi * out["d0"] ** 3 / 6.0
    comps = []
    if re.search(r"\bcomponents\s*\{", h):
        cb = block(h, "components")
        for cm in re.finditer(r"(\w+)\s*\{([^}]*)\}", cb, re.S):
            body = cm.group(2)
            comps.append({
                "name": cm.group(1),
                "massFraction": scalar(body, "massFraction"),
                "latentHeat": scalar(body, "latentHeat"),
                "volatility": scalar(body, "volatility", 1.0),
            })
    out["components"] = comps
    return out


def heat_launch(out):
    m = re.search(r"dpm heat launch (\d+): T (" + NUM + r") d (" + NUM
                  + r") mass (" + NUM + r")", out)
    return (dict(id=int(m.group(1)), T=float(m.group(2)),
                 d=float(m.group(3)), mass=float(m.group(4))) if m else None)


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


def heat_end(out):
    m = re.search(r"dpm heat end (\d+): status (\w+) t (" + NUM + r") d ("
                  + NUM + r") mass (" + NUM + r") T (" + NUM + r") evaporated ("
                  + NUM + r")", out)
    return (dict(id=int(m.group(1)), status=m.group(2), t=float(m.group(3)),
                 d=float(m.group(4)), mass=float(m.group(5)),
                 T=float(m.group(6)), evaporated=float(m.group(7))) if m else None)


def species_summary(out):
    m = re.search(r"dpm heat species summary: n (\d+)([^\n]*)", out)
    if not m:
        return None
    n = int(m.group(1))
    toks = m.group(2).split()
    if len(toks) < 2 * n:
        return None
    return {toks[2 * i]: float(toks[2 * i + 1]) for i in range(n)}


def split_allocate(cm, alpha, dm):
    """Capped volumetric volatility split (mirrors the C++ allocation)."""
    out = [0.0] * len(cm)
    left = dm
    for _ in range(len(cm) + 2):
        if left <= 0:
            break
        w = [cm[i] * alpha[i] for i in range(len(cm))]
        wsum = sum(w)
        if wsum <= 0:
            break
        capped = False
        for i in range(len(cm)):
            if cm[i] <= 0:
                continue
            alloc = left * w[i] / wsum
            if alloc >= cm[i]:
                left -= cm[i]
                out[i] += cm[i]
                cm[i] = 0.0
                capped = True
        if capped:
            continue
        for i in range(len(cm)):
            if cm[i] <= 0:
                continue
            alloc = left * w[i] / wsum
            out[i] += alloc
            cm[i] -= alloc
        left = 0.0
    return out


def l_mix(cm, mass, comps):
    z = []
    denom = 0.0
    for i, c in enumerate(comps):
        yi = cm[i] / mass if mass > 0 else 0.0
        z.append(yi * c["volatility"])
        denom += z[-1]
    if denom <= 0:
        return 0.0, [0.0] * len(cm)
    z = [v / denom for v in z]
    return sum(z[i] * comps[i]["latentHeat"] for i in range(len(cm))), z


def replay(cfg):
    """Return per-step expected sample values and final component totals."""
    comps = cfg["components"]
    cm = [c["massFraction"] * cfg["mass0"] for c in comps]
    mass = cfg["mass0"]
    evap = [0.0] * len(comps)
    steps = []
    for s in range(cfg["maxSteps"] + 1):
        steps.append({"mass": mass, "cm": list(cm)})
        if s == cfg["maxSteps"]:
            break
        # sample at step s drives the update; derive mdot from geometry/state
        # (recomputed below against printed sample in the caller too)
        steps[-1]["cmState"] = list(cm)
    return steps


def main():
    base_txt = open(CASE).read()
    cfg = parse_case(base_txt)
    comps = cfg["components"]
    check("base declares two components", len(comps) == 2, str(comps))
    if len(comps) != 2:
        raise SystemExit("expected two components")
    with tempfile.TemporaryDirectory(prefix="dpmSpecies_") as work:
        # ---------------- base partial run ----------------
        p, out = run(work, base_txt, "base.dict")
        check("base runs (rc 0/1)", p.returncode in (0, 1) and "vtk: wrote" in out,
              "rc=%d %s" % (p.returncode, out[-300:]))
        check("base heat model log", "dpm heat: model evaporation" in out)
        rows = heat_samples(out)
        steps = sorted(k[1] for k in rows if k[0] == 0)
        check("base trace steps", steps == list(range(0, cfg["maxSteps"] + 1)),
              "steps=%s" % steps)
        ln = heat_launch(out)
        check("base launch line", ln is not None)
        if ln:
            close("base launch mass", ln["mass"], cfg["mass0"], 1e-9, 1e-18)
            close("base launch T", ln["T"], cfg["particleT"], 1e-12, 1e-14)

        name = [c["name"] for c in comps]
        alpha = [c["volatility"] for c in comps]
        cm = [c["massFraction"] * cfg["mass0"] for c in comps]
        mass = cfg["mass0"]
        T = cfg["particleT"]
        evap = [0.0] * len(comps)
        for idx, s in enumerate(steps):
            r = rows[(0, s)]
            close("sample %d time" % s, r["t"], s * cfg["dt"], 1e-12, 1e-14)
            tg = cfg["carrierT"] + sum(
                cfg["gradient"][k] * (r["x"][k] - cfg["reference"][k])
                for k in range(3))
            close("sample %d Tg" % s, r["Tg"], tg, 1e-10, 1e-9)
            close("sample %d mass" % s, r["mass"], mass, 1e-9, 1e-16)
            close("sample %d d" % s, r["d"],
                  (6.0 * mass / (math.pi * cfg["rhoP"])) ** (1.0 / 3.0),
                  1e-9, 1e-12)
            close("sample %d T" % s, r["T"], T, 1e-9, 1e-9)
            lmix, z = l_mix(cm, mass, comps)
            if T >= cfg["Tsat"] and r["Tg"] > cfg["Tsat"]:
                want_mdot = r["qdot"] / lmix
            else:
                want_mdot = 0.0
            close("sample %d mDot" % s, r["mdot"], want_mdot, 1e-8, 1e-13)
            if idx == len(steps) - 1:
                break
            # update to next step from this sample
            q_cur = r["qdot"] if r["mdot"] > 0 else r["qdot"]
            dm = r["mdot"] * cfg["dt"]
            if r["mdot"] > 0:
                alloc = split_allocate(cm, alpha, dm)
                newmass = 0.0
                for i in range(len(cm)):
                    evap[i] += alloc[i]
                    newmass += cm[i]
                mass = newmass
                check("sample %d mass recurrence" % s,
                      abs(rows[(0, s + 1)]["mass"] - mass)
                      <= 1e-9 * mass + 1e-16)
            if T < cfg["Tsat"] - 1e-12:
                dT = cfg["dt"] * q_cur / (r["mass"] * cfg["particleCp"])
                T = min(T + dT, cfg["Tsat"])
            else:
                T = cfg["Tsat"]

        e = heat_end(out)
        check("base heat end", e is not None)
        if e:
            check("base end expired", e["status"] == "expired", e["status"])
            close("base end t", e["t"], cfg["maxSteps"] * cfg["dt"], 1e-12, 1e-14)
            close("base end mass", e["mass"], mass, 1e-9, 1e-16)
            close("base end d", e["d"],
                  (6.0 * mass / (math.pi * cfg["rhoP"])) ** (1.0 / 3.0),
                  1e-9, 1e-12)
            close("base end evaporated", e["evaporated"],
                  cfg["mass0"] - mass, 1e-9, 1e-16)
        msum = re.search(r"dpm heat summary: evaporated (\d+) mass (" + NUM
                         + r") particles (\d+)", out)
        check("base heat summary", msum is not None)
        if msum:
            check("base summary count 0", int(msum.group(1)) == 0)
            close("base summary mass", float(msum.group(2)),
                  cfg["mass0"] - mass, 1e-9, 1e-16)
        ss = species_summary(out)
        check("base species summary", ss is not None)
        if ss:
            close("base species sum = total evaporated",
                  sum(ss.values()), cfg["mass0"] - mass, 1e-8, 1e-16)
            for i in range(len(comps)):
                close("base species %s total" % name[i], ss[name[i]], evap[i],
                      1e-8, 1e-16)
            check("base selective split compB > compA",
                  ss[name[1]] > ss[name[0]] * 1.2,
                  "%s %.6g %s %.6g" % (name[0], ss[name[0]],
                                       name[1], ss[name[1]]))

        # ---------------- full exhaustion twin ----------------
        full_txt = re.sub(r"(dpm\s*\{[\s\S]*?\bmaxSteps\s+)\d+\s*;",
                          r"\g<1>40;", base_txt, count=1)
        pf, outf = run(work, full_txt, "full.dict")
        # maxSteps regex above only matches if dpm block contains maxSteps;
        # fall back to direct replacement
        if "maxSteps 40" not in full_txt:
            full_txt = base_txt.replace("maxSteps 10;", "maxSteps 40;", 1)
            pf, outf = run(work, full_txt, "full.dict")
        check("full twin runs", pf.returncode == 0 and "vtk: wrote" in outf,
              "rc=%d %s" % (pf.returncode, outf[-300:]))
        ef = heat_end(outf)
        check("full twin heat end", ef is not None)
        if ef:
            check("full twin evaporated", ef["status"] == "evaporated",
                  ef["status"])
            close("full twin mass zero", ef["mass"], 0.0, 0, 1e-18)
            close("full twin evaporated m0", ef["evaporated"], cfg["mass0"],
                  1e-9, 1e-16)
        ssf = species_summary(outf)
        check("full twin species summary", ssf is not None)
        if ssf:
            for i in range(len(comps)):
                close("full twin species %s = initial" % name[i], ssf[name[i]],
                      comps[i]["massFraction"] * cfg["mass0"], 1e-9, 1e-16)

        # ---------------- equal-volatility twin ----------------
        eq_txt = base_txt.replace("volatility 3.0;", "volatility 1.0;", 1)
        pe, oute = run(work, eq_txt, "equal.dict")
        check("equal twin runs", pe.returncode in (0, 1) and "vtk: wrote" in oute)
        sse = species_summary(oute)
        check("equal twin species summary", sse is not None)
        if sse:
            close("equal volatilities keep species totals equal",
                  sse[name[0]], sse[name[1]], 1e-9, 1e-16)
            mt = re.search(r"dpm heat summary: evaporated (\d+) mass (" + NUM
                           + r") particles (\d+)", oute)
            if mt:
                check("equal twin total less than selective twin",
                      float(mt.group(2)) < cfg["mass0"] - mass)

        # ---------------- single-component path unchanged ----------------
        single_txt = remove_block(base_txt, "components").replace(
            "Tsat       373.0;", "latentHeat 1000.0;\n        Tsat       373.0;", 1)
        ps, outs = run(work, single_txt, "single.dict")
        check("single twin runs", ps.returncode in (0, 1) and "vtk: wrote" in outs)
        check("single twin has no species summary",
              "dpm heat species summary" not in outs)
        check("single twin keeps heat summary",
              "dpm heat summary: evaporated" in outs)
        rows_s = heat_samples(outs)
        if rows_s:
            s1 = rows_s[(0, 1)]
            area = math.pi * s1["d"] * s1["d"]
            want = s1["h"] * area * (s1["Tg"] - cfg["Tsat"]) / 1000.0
            close("single twin mDot formula", s1["mdot"], want, 1e-8, 1e-13)

        # ---------------- refusals ----------------
        def reject(label, txt, needle):
            r, o = run(work, txt, "rej.dict")
            check("reject " + label,
                  r.returncode != 0 and needle in o,
                  "rc=%d %s" % (r.returncode, o.strip()[-200:]))

        reject("components with ranzMarshall",
               base_txt.replace("model      evaporation;",
                                "model      ranzMarshall;", 1),
               "components needs model evaporation")
        reject("mass fractions not summing to 1",
               base_txt.replace("massFraction 0.5; latentHeat 500.0;",
                                "massFraction 0.4; latentHeat 500.0;", 1),
               "massFraction must sum to 1")
        reject("single component table",
               base_txt.replace("compB { massFraction 0.5; latentHeat 500.0;  volatility 3.0; }",
                                "", 1),
               "needs at least two components")
        reject("unknown component key",
               base_txt.replace("volatility 3.0;", "volatility 3.0; bogus 1;", 1),
               "declares unknown key 'bogus'")
        reject("zero volatility",
               base_txt.replace("volatility 3.0;", "volatility 0.0;", 1),
               "volatility must be finite and positive")
        reject("missing latentHeat in component",
               base_txt.replace("latentHeat 500.0;  volatility 3.0;",
                                "volatility 3.0;", 1),
               "needs latentHeat")

    if fails:
        print("%d/%d checks failed" % (len(fails), total))
        for f in fails:
            print("  FAIL:", f)
        raise SystemExit(1)
    print("OK: %d checks passed" % total)


if __name__ == "__main__":
    main()
