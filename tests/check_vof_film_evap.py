#!/usr/bin/env python3
"""Verify 5.572 FILMEVAP: wall-film evaporation under a prescribed heat flux.

usage: check_vof_film_evap.py <chflow-vof> <caseStill.dict> <caseDrain.dict>

Pure stdlib.  The film is standalone (no alpha/gas), so the evaporative flux is
m'' = q'' / L (kg/(m2 s)), every wet face loses min(delta, dt q''/(rho L)) per
step after the advective sweep, and a face that reaches zero stops evaporating.
The checker re-derives the stationary dry-out sequence exactly, verifies every
drain step's volume/mass balance `vol + cumEvapVol == vol0`, confirms the
evaporation-free twins keep the 5.499 output and conserved volume, and refuses
malformed evaporation blocks.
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
CASE_STILL = os.path.abspath(sys.argv[2])
CASE_DRAIN = os.path.abspath(sys.argv[3])
NUM = r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?"
fails = []
total = 0


def check(name, ok, detail=""):
    global total
    total += 1
    if not ok:
        fails.append(("%s %s" % (name, detail)).strip())


def close(name, got, want, rtol=1e-10, atol=1e-14):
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


def parse_case(text):
    text = re.sub(r"//[^\n]*", "", text)
    fd = block(text, "film")
    td = block(text, "time")
    ed = block(fd, "evaporation")
    blk = block(text, "block")
    cells = re.search(r"cells\s*\(\s*(\d+)\s+(\d+)\s+(\d+)\s*\)", blk)
    nz = int(cells.group(3))
    ny = int(cells.group(2))
    # left patch spans one cell in x -> ny*nz faces (same as vofFilm mesh)
    return dict(
        thickness=scalar(fd, "thickness"), rho=scalar(fd, "rho"),
        dt=scalar(td, "dt"), endTime=scalar(td, "endTime"),
        qflux=scalar(ed, "heatFlux"), latent=scalar(ed, "latentHeat"),
        patchFaces=ny * nz)


def parse_steps(out):
    rows = {}
    for line in out.splitlines():
        m = re.search(
            r"vof film t (" + NUM + r") vol (" + NUM + r") volErr (" + NUM
            + r") min (" + NUM + r") max (" + NUM + r") mean (" + NUM
            + r") uMax (" + NUM + r") maxCourant (" + NUM + r") substeps (\d+)"
            + r" active (\d+)", line)
        if m:
            g = [float(m.group(i)) for i in range(1, 9)]
            rows.setdefault(round(g[0], 12), {}).update(
                t=g[0], vol=g[1], volErr=g[2], dmin=g[3], dmax=g[4],
                dmean=g[5], umax=g[6], courant=g[7],
                substeps=int(m.group(9)), active=int(m.group(10)))
            continue
        m = re.search(
            r"vof film evaporation t (" + NUM + r") evapVol (" + NUM
            + r") evapMass (" + NUM + r") cumMass (" + NUM + r") balanceErr ("
            + NUM + r") dryFaces (\d+)", line)
        if m:
            rows.setdefault(round(float(m.group(1)), 12), {}).update(
                evapVol=float(m.group(2)), evapMass=float(m.group(3)),
                cumMass=float(m.group(4)), bal=float(m.group(5)),
                dry=int(m.group(6)))
    return rows


def verify_still(work, text, cfg):
    r, out = run(work, text, "still.dict")
    check("still runs", r.returncode == 0, out[-400:])
    if r.returncode != 0:
        return
    check("still config log", "vof film evaporation: heatFlux 200000 latentHeat 1000000 massFlux 0.2" in out)
    m0 = re.search(r"vof film start: .* volume (" + NUM + r") uMax (" + NUM + r")", out)
    check("still start line", m0 is not None)
    vol0 = float(m0.group(1)) if m0 else cfg["thickness"] * 0.1
    close("still vol0=1e-5", vol0, 1e-5, 1e-12, 1e-15)
    close("still uMax=0", float(m0.group(2)) if m0 else 0.0, 0.0, 0.0, 1e-15)
    rows = parse_steps(out)
    steps = sorted(rows)
    check("still has 4 steps", steps == [0.25, 0.5, 0.75, 1.0], str(steps))
    area = 0.1  # left wall: y in [0,1], z in [0,0.1]
    evap_delta = cfg["dt"] * cfg["qflux"] / (cfg["rho"] * cfg["latent"])
    close("still evap delta per step", evap_delta, 5e-5, 1e-12, 1e-15)
    cum = 0.0
    for k in range(4):
        st = rows.get(round(0.25 * (k + 1), 12), {})
        check("still row present step %d" % (k + 1), "vol" in st and "evapVol" in st)
        if "vol" not in st or "evapVol" not in st:
            continue
        delta_before = max(0.0, cfg["thickness"] - k * evap_delta)
        rem = min(delta_before, evap_delta)
        delta_after = delta_before - rem
        want_vol = area * delta_after
        want_evap = area * rem
        close("still step %d vol" % (k + 1), st["vol"], want_vol, 1e-12, 1e-15)
        close("still step %d mean" % (k + 1), st["dmean"], delta_after, 1e-12, 1e-15)
        close("still step %d min" % (k + 1), st["dmin"], delta_after, 1e-12, 1e-15)
        close("still step %d max" % (k + 1), st["dmax"], delta_after, 1e-12, 1e-15)
        close("still step %d evapVol" % (k + 1), st["evapVol"], want_evap, 1e-12, 1e-15)
        close("still step %d evapMass" % (k + 1), st["evapMass"],
              cfg["rho"] * want_evap, 1e-12, 1e-15)
        cum += want_evap
        close("still step %d cumMass" % (k + 1), st["cumMass"],
              cfg["rho"] * cum, 1e-12, 1e-15)
        check("still step %d balance exact" % (k + 1), abs(st["bal"]) <= 1e-12,
              "bal=%.3e" % st["bal"])
        want_dry = cfg["patchFaces"] if (delta_before > 0 and delta_after <= 1e-15) else 0
        check("still step %d dryFaces" % (k + 1), st["dry"] == want_dry,
              "got %d want %d" % (st["dry"], want_dry))
        want_active = cfg["patchFaces"] if delta_after > 0 else 0
        check("still step %d active" % (k + 1), st["active"] == want_active,
              "got %d want %d" % (st["active"], want_active))
    mm = re.search(r"vof film evaporation summary: evapVol (" + NUM
                   + r") evapMass (" + NUM + r") balanceErr (" + NUM + r")", out)
    check("still summary line", mm is not None)
    if mm:
        close("still summary evapVol", float(mm.group(1)), 1e-5, 1e-12, 1e-15)
        close("still summary evapMass", float(mm.group(2)), 0.01, 1e-12, 1e-15)
        check("still summary balance exact", abs(float(mm.group(3))) <= 1e-12)
    # evaporation-free twin: same deck without evaporation{} (and same zero
    # gravity) keeps volume and prints no evaporation lines
    twin = remove_block(text, "evaporation")
    r2, out2 = run(work, twin, "still_noevap.dict")
    check("still no-evap twin runs", r2.returncode == 0, out2[-300:])
    if r2.returncode == 0:
        check("still no-evap no log", "vof film evaporation" not in out2)
        rows2 = parse_steps(out2)
        check("still no-evap no evap rows",
              all("evapVol" not in v for v in rows2.values()))
        close("still no-evap keeps volume",
              rows2[1.0]["vol"], vol0, 1e-12, 1e-15)


def verify_drain(work, text, cfg):
    r, out = run(work, text, "drain.dict")
    check("drain runs", r.returncode == 0, out[-400:])
    if r.returncode != 0:
        return
    check("drain config log", "vof film evaporation: heatFlux 20000 latentHeat 1000000 massFlux 0.02" in out)
    m0 = re.search(r"vof film start: .* volume (" + NUM + r") uMax (" + NUM + r")", out)
    check("drain start line", m0 is not None)
    vol0 = float(m0.group(1)) if m0 else 2.5e-6
    close("drain vol0=2.5e-6", vol0, 2.5e-6, 1e-12, 1e-15)
    rows = parse_steps(out)
    steps = sorted(rows)
    check("drain has 4 steps", steps == [0.25, 0.5, 0.75, 1.0], str(steps))
    cum = 0.0
    prev_vol = vol0
    for k in range(4):
        st = rows.get(round(0.25 * (k + 1), 12), {})
        check("drain row step %d" % (k + 1), "vol" in st and "evapVol" in st)
        if "vol" not in st or "evapVol" not in st:
            continue
        check("drain step %d active>=0" % (k + 1), 0 <= st["active"] <= cfg["patchFaces"])
        check("drain step %d min>=0" % (k + 1), st["dmin"] >= -1e-15)
        close("drain step %d evapMass=rho*evapVol" % (k + 1), st["evapMass"],
              cfg["rho"] * st["evapVol"], 1e-12, 1e-15)
        cum += st["evapVol"]
        check("drain step %d balance" % (k + 1),
              abs(st["vol"] + cum - vol0) <= 1e-9 * vol0,
              "vol=%.12g cum=%.12g vol0=%.12g" % (st["vol"], cum, vol0))
        close("drain step %d cumMass" % (k + 1), st["cumMass"],
              cfg["rho"] * cum, 1e-12, 1e-15)
        check("drain step %d balanceErr<=1e-12" % (k + 1), abs(st["bal"]) <= 1e-12,
              "bal=%.3e" % st["bal"])
        check("drain step %d evaporation >0" % (k + 1), st["evapVol"] > 0,
              "evapVol=%.3e" % st["evapVol"])
        check("drain step %d volume nonincreasing" % (k + 1),
              st["vol"] <= prev_vol + 1e-15)
        prev_vol = st["vol"]
    mm = re.search(r"vof film evaporation summary: evapVol (" + NUM
                   + r") evapMass (" + NUM + r") balanceErr (" + NUM + r")", out)
    check("drain summary line", mm is not None)
    if mm:
        close("drain summary evapVol", float(mm.group(1)), cum, 1e-12, 1e-15)
        close("drain summary evapMass", float(mm.group(2)), cfg["rho"] * cum,
              1e-12, 1e-15)
        check("drain summary balance", abs(float(mm.group(3))) <= 1e-12)
        check("drain leaves film", rows[1.0]["vol"] > 0 and rows[1.0]["active"] > 0)
    # no-evaporation twin: conserved volume and no evaporation logs
    twin = remove_block(text, "evaporation")
    r2, out2 = run(work, twin, "drain_noevap.dict")
    check("drain no-evap twin runs", r2.returncode == 0, out2[-300:])
    if r2.returncode == 0:
        check("drain no-evap no log", "vof film evaporation" not in out2)
        rows2 = parse_steps(out2)
        check("drain no-evap no evap rows",
              all("evapVol" not in v for v in rows2.values()))
        close("drain no-evap keeps volume", rows2[1.0]["vol"], vol0, 1e-10, 1e-15)


def verify_rejects(work, text):
    def reject(label, bad, needle):
        check("reject text applied: " + label, bad != text)
        r, o = run(work, bad, "reject.dict")
        check("reject " + label, r.returncode != 0 and needle in o,
              "rc=%d out=%s" % (r.returncode, o[-200:].replace("\n", " ")))

    reject("zero heatFlux", text.replace("heatFlux   2.0e5;", "heatFlux   0;", 1),
           "evaporation heatFlux must be finite and positive")
    reject("negative heatFlux", text.replace("heatFlux   2.0e5;", "heatFlux   -1;", 1),
           "evaporation heatFlux must be finite and positive")
    reject("nan heatFlux", text.replace("heatFlux   2.0e5;", "heatFlux   nan;", 1),
           "evaporation heatFlux must be finite and positive")
    reject("zero latentHeat", text.replace("latentHeat 1.0e6;", "latentHeat 0;", 1),
           "evaporation latentHeat must be finite and positive")
    reject("negative latentHeat", text.replace("latentHeat 1.0e6;", "latentHeat -1;", 1),
           "evaporation latentHeat must be finite and positive")
    reject("nan latentHeat", text.replace("latentHeat 1.0e6;", "latentHeat nan;", 1),
           "evaporation latentHeat must be finite and positive")
    reject("missing heatFlux",
           text.replace("        heatFlux   2.0e5;\n", "", 1),
           "evaporation needs heatFlux")
    reject("missing latentHeat",
           text.replace("        latentHeat 1.0e6;\n", "", 1),
           "evaporation needs latentHeat")
    reject("unknown evaporation key",
           text.replace("        latentHeat 1.0e6;",
                        "        latentHeat 1.0e6;\n        massFlux 1;", 1),
           "evaporation declares unknown key 'massFlux'")
    reject("evaporation outside film",
           text.replace("film\n{", "evaporation { heatFlux 1; latentHeat 1; }\nfilm\n{", 1),
           "evaporation{} belongs inside film{}")


def main():
    still = open(CASE_STILL).read()
    drain = open(CASE_DRAIN).read()
    cfg_still = parse_case(still)
    cfg_drain = parse_case(drain)
    with tempfile.TemporaryDirectory() as work:
        verify_still(work, still, cfg_still)
        verify_drain(work, drain, cfg_drain)
        verify_rejects(work, still)
    if fails:
        print("vof film evaporation FAILED %d of %d checks:" % (len(fails), total))
        for f in fails[:30]:
            print("  -", f)
        sys.exit(1)
    print("vof film evaporation OK: %d checks -- exact dry-out, advected "
          "mass balance, evaporation-free twins, 10 refusals" % total)


main()
