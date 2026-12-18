#!/usr/bin/env python3
"""5.527 (GLTRANS): independent verification of transient gas lift on a
serial two-fluid wellbore (chflow-1d-twofluid).

usage: check_two_fluid_gas_lift.py <exe> <caseOpen> <caseClose> <caseChoked>
       <caseShut>

The kernel adds a top-level `gasLift { }` block: one IPO valve at `at` fed by
a lumped isothermal ideal-gas casing volume V_c at T_c, with casing pressure
evolving by implicit Euler on
    V_c/(gasR T_c) (Pc_new - Pc_old) = dt (supply - mdot(Pc_new, Pt)),
and mdot from the isentropic nozzle (GasLiftValve.h). The checker never
reads the kernel's steps: for every frame it re-derives the valve thresholds
Pvo/Pvc from the reported tubing pressure, recovers the pre-injection
tubing pressure from the reported post-injection one (the injection raises
the gas inventory by dt*mdot/area), replays the implicit-Euler casing solve
and the one-bit open/close hysteresis, and compares Pc, mdot, cum, open and
choked frame by frame.

Arms:
  * caseOpen   - starts closed below Pvo, supply lifts Pc through Pvo, valve
                 opens and injects; pt rises vs the stripped twin;
  * caseClose  - starts open above Pvo with zero supply, Pc falls with the
                 port open and seats at Pvc (hysteresis: it stays open past
                 Pvo on the way down), then freezes closed;
  * caseChoked - open at 6 MPa casing, pt/pc below the critical ratio so
                 choked == 1 with mdot > 0;
  * caseShut   - Pvo unreachable, valve stays closed, mdot == 0, cum == 0;
                 stripping the block leaves every non-gasLift line
                 byte-identical;
Loud rejections cover every declared range guard plus the unknown-key and
non-scalar gates.
"""

import math
import os
import re
import subprocess
import sys
import tempfile

if len(sys.argv) != 6:
    raise SystemExit(__doc__)
EXE, CASE_OPEN, CASE_CLOSE, CASE_CHOKED, CASE_SHUT = [
    os.path.abspath(a) for a in sys.argv[1:6]]
TMP = tempfile.mkdtemp(prefix="chflow-gltrans-")

FAILS = []
NCHECK = [0]


def check(name, cond, detail=""):
    NCHECK[0] += 1
    print(f"{'ok:  ' if cond else 'FAIL:'} {name} {detail}")
    if not cond:
        FAILS.append(name)


NUM = r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?"


def near(a, b, rtol=1e-9, atol=1e-12):
    return abs(a - b) <= rtol * abs(b) + atol


def run(path):
    r = subprocess.run([EXE, path], capture_output=True, text=True)
    return r.returncode, r.stdout + r.stderr


def run_text(text, tag):
    path = os.path.join(TMP, tag + ".dict")
    with open(path, "w") as fh:
        fh.write(text)
    return run(path)


def _block_span(text, key):
    m = re.search(r"(?m)^\s*" + re.escape(key) + r"\s*\{", text)
    if not m:
        raise SystemExit("block not found: " + key)
    i = m.start()
    j = text.index("{", m.start())
    depth = 0
    k = j
    while k < len(text):
        if text[k] == "{":
            depth += 1
        elif text[k] == "}":
            depth -= 1
            if depth == 0:
                return i, j, k
        k += 1
    raise SystemExit("unbalanced block: " + key)


def block_body(text, key):
    i, j, k = _block_span(text, key)
    return text[j:k + 1]


def strip_block(text, key):
    i, j, k = _block_span(text, key)
    return text[:i] + text[k + 1:]


def parse_scalars(body):
    return {m.group(1): float(m.group(2)) for m in
            re.finditer(r"(\w+)\s+(" + NUM + r")\s*;", body)}


def load_case(path):
    text = open(path).read()
    gl = parse_scalars(block_body(text, "gasLift"))
    fl = parse_scalars(block_body(text, "fluid"))
    pp = parse_scalars(block_body(text, "pipe"))
    tm = parse_scalars(block_body(text, "time"))
    return dict(text=text, gl=gl, gasR=fl["gasR"], length=pp["length"],
                diameter=pp["diameter"], sections=int(pp["sections"]),
                dt=tm["dt"], endTime=tm["endTime"])


def parse_frames(out):
    frames = []
    cur = None
    for line in out.splitlines():
        s = line.split("]", 1)[1].strip() if "]" in line else line.strip()
        m = re.match(r"t (" + NUM + r") vm ", s)
        if m:
            cur = dict(t=float(m.group(1)), cells={}, gl=None)
            frames.append(cur)
            continue
        if cur is None:
            continue
        m = re.match(
            r"gasLift cell (\d+) pt (" + NUM + r") pc (" + NUM + r") pvo ("
            + NUM + r") pvc (" + NUM + r") mdot (" + NUM + r") cum (" + NUM
            + r") open (\d) choked (\d)$", s)
        if m:
            cur["gl"] = dict(cell=int(m.group(1)), pt=float(m.group(2)),
                             pc=float(m.group(3)), pvo=float(m.group(4)),
                             pvc=float(m.group(5)), mdot=float(m.group(6)),
                             cum=float(m.group(7)), open=int(m.group(8)),
                             choked=int(m.group(9)))
            continue
        m = re.match(
            r"cell (\d+) alpha (" + NUM + r") water " + NUM + r" vsl " + NUM
            + r" vsg " + NUM + r"(?: T (" + NUM + r"))?", s)
        if m:
            ci = int(m.group(1))
            pm = re.search(r" p (" + NUM + r")(?: |$)", s)
            cur["cells"][ci] = dict(
                alpha=float(m.group(2)),
                T=float(m.group(3)) if m.group(3) else None,
                p=float(pm.group(1)) if pm else None)
    return frames


def thresholds(gl, pt):
    r = gl["areaRatio"]
    st = gl.get("springPressure", 0.0)
    return (gl["domePressure"] / (1.0 - r) + st - (r / (1.0 - r)) * pt,
            gl["domePressure"] + st * (1.0 - r))


def valve_flow(gl, pUp, rhoUp, pDown):
    if not (pDown > 0.0) or pDown >= pUp:
        return 0.0, False
    k = gl["kappa"]
    rc = (2.0 / (k + 1.0)) ** (k / (k - 1.0))
    r = pDown / pUp
    choked = r <= rc
    rs = rc if choked else r
    bracket = rs ** (2.0 / k) - rs ** ((k + 1.0) / k)
    flux2 = 2.0 * rhoUp * pUp * (k / (k - 1.0)) * bracket
    rate = gl["dischargeCoeff"] * gl["portArea"] * math.sqrt(
        flux2 if flux2 > 0.0 else 0.0)
    return rate, choked


def casing_step(gl, gasR, dt, pOld, openOld, pt):
    Tc = gl["casingTemperature"]
    cVol = gasR * Tc / gl["casingVolume"]
    pvo, pvc = thresholds(gl, pt)

    def rate_at(p):
        if not (p > pt):
            return 0.0, False
        rhoUp = p / (gasR * Tc)
        return valve_flow(gl, p, rhoUp, pt)

    def solve_open():
        def residual(p):
            r, c = rate_at(p)
            return p - pOld - dt * cVol * (gl["supplyRate"] - r), r, c
        lo = 0.0
        hi = max(pOld + dt * cVol * gl["supplyRate"], pt) + 1.0
        gHi, _, _ = residual(hi)
        grow = 0
        while gHi < 0.0 and grow < 200:
            hi *= 2.0
            gHi, _, _ = residual(hi)
            grow += 1
        if not (gHi >= 0.0):
            raise RuntimeError("no upper bracket")
        for _ in range(200):
            mid = 0.5 * (lo + hi)
            gM, _, _ = residual(mid)
            if gM > 0.0:
                hi = mid
            else:
                lo = mid
            if hi - lo <= 1e-12 * max(1.0, hi):
                break
        pOut = 0.5 * (lo + hi)
        rate, choked = rate_at(pOut)
        return pOut, rate, choked

    if not openOld:
        pTry = pOld + dt * cVol * gl["supplyRate"]
        if pTry >= pvo:
            pNew, rate, choked = solve_open()
            return pNew, rate, True, choked
        return pTry, 0.0, False, False
    pNew, rate, choked = solve_open()
    if pNew <= pvc and pvo >= pvc:
        return pOld + dt * cVol * gl["supplyRate"], 0.0, False, False
    return pNew, rate, True, choked


def header_values(out):
    m = re.search(r"twoFluid gasLift: at (" + NUM + r") casingVolume ("
                  + NUM + r") casingTemperature (" + NUM + r")"
                  r" casingPressure (" + NUM + r") supplyRate (" + NUM
                  + r") domePressure (" + NUM + r") areaRatio (" + NUM
                  + r") springPressure (" + NUM + r") portArea (" + NUM
                  + r") dischargeCoeff (" + NUM + r") kappa (" + NUM + r")",
                  out)
    return [float(m.group(i)) for i in range(1, 12)] if m else None


def analyze_deck(tag, case):
    path = os.path.join(TMP, tag + ".dict")
    with open(path, "w") as fh:
        fh.write(case["text"])
    rc, out = run(path)
    check(f"{tag}: app ran", rc == 0, out[-200:] if rc else "")
    gl = case["gl"]
    gasR = case["gasR"]
    dt = case["dt"]
    nSteps = int(round(case["endTime"] / dt))
    dx = case["length"] / case["sections"]
    area = 0.25 * math.pi * case["diameter"] ** 2
    cell = case["gl"]["at"]
    exp_cell = min(int(cell / dx), case["sections"] - 1)

    hv = header_values(out)
    check(f"{tag}: header echo present", hv is not None)
    if hv is not None:
        want = [gl[k] for k in ("at", "casingVolume", "casingTemperature",
                                "casingPressure", "supplyRate",
                                "domePressure", "areaRatio",
                                "springPressure", "portArea",
                                "dischargeCoeff", "kappa")]
        check(f"{tag}: header values echo the declaration",
              all(near(a, b, 1e-12, 1e-15) for a, b in zip(hv, want)))

    frames = parse_frames(out)
    check(f"{tag}: frame count == nSteps + 1", len(frames) == nSteps + 1,
          f"{len(frames)} vs {nSteps + 1}")
    check(f"{tag}: every frame has a gasLift line",
          all(f["gl"] is not None for f in frames))
    if not frames or any(f["gl"] is None for f in frames):
        return frames, out

    # frame times and cell index
    check(f"{tag}: frame times",
          all(near(f["t"], k * dt, 1e-9, 1e-9) for k, f in enumerate(frames)))
    check(f"{tag}: injection cell", all(f["gl"]["cell"] == exp_cell
                                        for f in frames),
          f"expect {exp_cell}")

    T0 = 300.0  # initial.temperature
    p0 = 20.0 * gasR * T0  # initial rhoG * gasR * T0
    f0 = frames[0]["gl"]
    pvo0, pvc0 = thresholds(gl, f0["pt"])
    check(f"{tag}: frame0 pt is the initial gas pressure",
          near(f0["pt"], p0, 1e-9, 1e-3), f"{f0['pt']} vs {p0}")
    check(f"{tag}: frame0 thresholds",
          near(f0["pvo"], pvo0, 1e-12, 1e-6)
          and near(f0["pvc"], pvc0, 1e-12, 1e-6))
    check(f"{tag}: frame0 state",
          f0["pc"] == gl["casingPressure"] and f0["mdot"] == 0.0
          and f0["cum"] == 0.0 and f0["open"] == 0 and f0["choked"] == 0)

    # frame-by-frame replay from the reported state
    pc_old = gl["casingPressure"]
    open_old = False
    cum = 0.0
    max_pc_err = max_md_err = max_cum_err = 0.0
    for k in range(1, len(frames)):
        f = frames[k]
        g = f["gl"]
        cdat = f["cells"].get(g["cell"])
        if cdat is None:
            check(f"{tag}: cell {g['cell']} row present at frame {k}", False)
            break
        alpha = cdat["alpha"]
        T = cdat["T"] if cdat["T"] is not None else T0
        ag = 1.0 - alpha
        # recover the pre-injection tubing pressure from the reported
        # post-injection one by a contraction fixed point on the port rate
        rate = 0.0
        for _ in range(200):
            pt_before = g["pt"] - (dt * rate / area) * gasR * T / (ag * dx)
            pNew, rateNew, openNew, chokedNew = casing_step(
                gl, gasR, dt, pc_old, open_old, pt_before)
            if abs(rateNew - rate) <= 1e-15 + 1e-14 * abs(rateNew):
                rate = rateNew
                break
            rate = rateNew
        if rate > 0.0:
            cum += dt * rate
        max_pc_err = max(max_pc_err, abs(pNew - g["pc"]))
        max_md_err = max(max_md_err, abs(rate - g["mdot"]))
        max_cum_err = max(max_cum_err, abs(cum - g["cum"]))
        if not (near(g["pc"], pNew, 1e-8, 1e-2)
                and near(g["mdot"], rate, 1e-8, 1e-14)
                and near(g["cum"], cum, 1e-8, 1e-14)
                and g["open"] == (1 if openNew else 0)
                and g["choked"] == (1 if chokedNew else 0)):
            check(f"{tag}: frame {k} replay mismatch", False,
                  f"pc {g['pc']!r}/{pNew!r} mdot {g['mdot']!r}/{rate!r}"
                  f" cum {g['cum']!r}/{cum!r} open {g['open']}/{openNew}"
                  f" choked {g['choked']}/{chokedNew}")
            break
        # printed Pvo/Pvc are evaluated at the reported post-injection pt
        pvo, pvc = thresholds(gl, g["pt"])
        if not (near(g["pvo"], pvo, 1e-9, 1e-3)
                and near(g["pvc"], pvc, 1e-9, 1e-3)):
            check(f"{tag}: frame {k} threshold mismatch", False,
                  f"pvo {g['pvo']!r}/{pvo!r} pvc {g['pvc']!r}/{pvc!r}")
            break
        pc_old, open_old = pNew, openNew
    else:
        check(f"{tag}: frame-by-frame replay ({len(frames) - 1} steps)",
              True,
              f"max |dPc| {max_pc_err:.2e} Pa, |dmdot| {max_md_err:.2e},"
              f" |dcum| {max_cum_err:.2e}")
    return frames, out


def main():
    decks = {}
    for tag, path in (("open", CASE_OPEN), ("close", CASE_CLOSE),
                      ("choked", CASE_CHOKED), ("shut", CASE_SHUT)):
        decks[tag] = load_case(path)
    res = {}
    for tag, case in decks.items():
        res[tag] = analyze_deck(tag, case)

    # ---- behavioural assertions ------------------------------------------
    fo, out_o = res["open"]
    go = [f["gl"] for f in fo]
    opens = [k for k, g in enumerate(go) if g["open"] == 1]
    check("open: starts closed for a while then opens once",
          len(opens) > 0 and opens[0] > 1
          and all(g["open"] == 1 for g in go[opens[0]:]))
    check("open: closed frames carry mdot 0 and cum 0",
          all(g["mdot"] == 0.0 and g["cum"] == 0.0
              for g in go[:opens[0]]))
    check("open: open frames inject (mdot > 0, cum grows)",
          all(g["mdot"] > 0.0 for g in go[opens[0]:])
          and all(b["cum"] > a["cum"]
                  for a, b in zip(go[opens[0]:], go[opens[0] + 1:])))
    check("open: injection raises the tubing pressure",
          go[-1]["pt"] > go[0]["pt"] + 1.0e4,
          f"{go[0]['pt']:.1f} -> {go[-1]['pt']:.1f} Pa")
    check("open: never chokes in this arm", all(g["choked"] == 0 for g in go))

    fc, out_c = res["close"]
    gc = [f["gl"] for f in fc]
    check("close: frame1 is open (starts above Pvo)",
          gc[1]["open"] == 1 and gc[1]["mdot"] > 0.0)
    closed = [k for k in range(1, len(gc)) if gc[k]["open"] == 0]
    check("close: seats later and stays seated",
          len(closed) > 1 and all(g["open"] == 0 for g in gc[closed[0]:]),
          f"first closed frame {closed[0] if closed else None}")
    kc = closed[0] if closed else 1
    check("close: hysteresis holds it open while pc > Pvc",
          all(g["pc"] > gl_pvc(g) - 1e-6 for g in gc[1:kc]),
          f"frames 1..{kc - 1}")
    check("close: closed state freezes pc, mdot 0, cum constant",
          all(g["pc"] == gc[kc]["pc"] and g["mdot"] == 0.0
              and g["cum"] == gc[kc]["cum"] for g in gc[kc:]))
    check("close: still above Pvc when it seats (Pvo pass did not close it)",
          gc[kc]["pc"] > thresholds(decks["close"]["gl"], gc[kc]["pt"])[1],
          f"pc {gc[kc]['pc']:.1f} > Pvc "
          f"{thresholds(decks['close']['gl'], gc[kc]['pt'])[1]:.1f}")

    fk, out_k = res["choked"]
    gk = [f["gl"] for f in fk]
    kappa = decks["choked"]["gl"]["kappa"]
    rcrit = (2.0 / (kappa + 1.0)) ** (kappa / (kappa - 1.0))
    opk = [g for g in gk if g["open"] == 1]
    check("choked: opens and stays open", len(opk) >= len(gk) - 1
          and gk[1]["open"] == 1)
    check("choked: every open frame is choked",
          all(g["choked"] == 1 for g in opk))
    check("choked: pt/pc at or below the critical ratio",
          all(g["pt"] / g["pc"] <= rcrit * (1.0 + 1e-9) for g in opk),
          f"rcrit {rcrit:.6f}")
    check("choked: port flows", all(g["mdot"] > 0.0 for g in opk))

    fs, out_s = res["shut"]
    gs = [f["gl"] for f in fs]
    gl_s = decks["shut"]["gl"]
    cVol = decks["shut"]["gasR"] * gl_s["casingTemperature"] / gl_s[
        "casingVolume"]
    check("shut: valve stays closed, mdot 0, cum 0",
          all(g["open"] == 0 and g["mdot"] == 0.0 and g["cum"] == 0.0
              and g["choked"] == 0 for g in gs))
    check("shut: casing pressure rises linearly by dt*cVol*supply",
          all(near(g["pc"], gl_s["casingPressure"]
                   + k * decks["shut"]["dt"] * cVol * gl_s["supplyRate"],
                   1e-9, 1e-3) for k, g in enumerate(gs)))
    check("shut: tubing pressure untouched",
          all(near(g["pt"], gs[0]["pt"], 1e-12, 1e-4) for g in gs))

    # gated twin: stripping gasLift from the shut deck leaves every other
    # line byte-identical (no injection happened)
    twin = strip_block(decks["shut"]["text"], "gasLift")
    rc_t, out_t = run_text(twin, "shut_twin")
    check("shut twin ran", rc_t == 0)
    check("shut twin: non-gasLift lines byte-identical",
          out_t == "".join(ln for ln in out_s.splitlines(keepends=True)
                           if "twoFluid gasLift:" not in ln
                           and "gasLift cell " not in ln))

    # open twin: stripping gasLift removes the injection and lowers final pt
    twin_o = strip_block(decks["open"]["text"], "gasLift")
    rc_to, out_to = run_text(twin_o, "open_twin")
    check("open twin ran", rc_to == 0)
    check("open twin: no gasLift report lines",
          "gasLift cell " not in out_to and "twoFluid gasLift:" not in out_to)
    ft_o = parse_frames(out_to)
    do = decks["open"]
    exp_cell = min(int(do["gl"]["at"] / (do["length"] / do["sections"])),
                   do["sections"] - 1)
    check("open twin: no gasLift state, cell pressure shows injected gas",
          len(ft_o) == len(fo)
          and ft_o[-1]["cells"][exp_cell]["p"] is not None
          and fo[-1]["gl"]["pt"] > ft_o[-1]["cells"][exp_cell]["p"] + 1.0e3,
          f"with {fo[-1]['gl']['pt']:.1f} Pa vs twin "
          f"{ft_o[-1]['cells'][exp_cell]['p'] if ft_o else None}")
    # final registered t-line dp differs because of the injected gas
    t_o = [ln for ln in out_o.splitlines() if " vm " in ln][-1]
    t_t = [ln for ln in out_to.splitlines() if " vm " in ln][-1]
    check("open twin: final frame differs (injection changed the solve)",
          t_o != t_t)

    # ---- loud rejections --------------------------------------------------
    src = decks["shut"]["text"]

    def expect(tag, text, needle):
        rc_b, out_b = run_text(text, tag)
        check(f"reject {tag}", rc_b != 0 and needle in out_b, out_b[-140:])

    def mut(old, new, count=1):
        assert old in src, old
        return src.replace(old, new, count)

    expect("unknown key", mut("gasLift\n{\n", "gasLift\n{\n    bogusKey 1;\n"),
           "unknown key 'bogusKey'")
    expect("missing at", mut("    at 10.0;\n", ""), "gasLift needs at")
    expect("negative at", mut("at 10.0;", "at -1;"),
           "at must be non-negative")
    expect("at beyond the pipe", mut("at 10.0;", "at 30.0;"),
           "at must lie in [0, pipe length]")
    expect("non-scalar at", mut("at 10.0;", "at word;"),
           "at must be a number")
    expect("zero casingVolume", mut("casingVolume 0.01;", "casingVolume 0;"),
           "casingVolume must be positive")
    expect("zero casingTemperature",
           mut("casingTemperature 300;", "casingTemperature 0;"),
           "casingTemperature must be positive")
    expect("zero casingPressure",
           mut("casingPressure 3.4e6;", "casingPressure 0;"),
           "casingPressure must be positive")
    expect("negative supplyRate",
           mut("supplyRate 0.005;", "supplyRate -0.1;"),
           "supplyRate must be non-negative")
    expect("zero domePressure",
           mut("domePressure 5e6;", "domePressure 0;"),
           "domePressure must be positive")
    expect("areaRatio 1", mut("areaRatio 0.25;", "areaRatio 1.0;"),
           "areaRatio must lie in (0, 1)")
    expect("negative springPressure",
           mut("springPressure 0;", "springPressure -1;"),
           "springPressure must be non-negative")
    expect("zero portArea", mut("portArea 2e-6;", "portArea 0;"),
           "portArea must be positive")
    expect("dischargeCoeff > 1",
           mut("dischargeCoeff 0.85;", "dischargeCoeff 1.2;"),
           "dischargeCoeff must lie in (0, 1]")
    expect("kappa == 1", mut("kappa 1.3;", "kappa 1.0;"),
           "kappa must exceed 1")
    expect("no gas EOS", mut("gasR 500; ", ""),
           "gasLift needs the gas EOS")

    print(f"\n{NCHECK[0] - len(FAILS)}/{NCHECK[0]} checks passed")
    if FAILS:
        raise SystemExit("FAILED: " + ", ".join(FAILS))


def gl_pvc(g):
    return g["pvc"]


if __name__ == "__main__":
    main()
