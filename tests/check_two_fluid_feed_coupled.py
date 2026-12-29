#!/usr/bin/env python3
"""5.679 (K4 FEEDCPL, P0-1 seventh increment): the distributed feed temperature
source on the five-row fully-coupled block Newton
(`sixEquation { implicitPV true; fullyCoupled true; }` + `feed{}` with
`temperature`), chflow-1d-twofluid.

usage: check_two_fluid_feed_coupled.py <exe> <caseFeed>

The feed block already injected liquid/gas stock explicitly after the
corrector (5.519 DISTFEED).  The temperature of that injected mass now also
enters the coupled R5 energy residual as the same conductance kFeed =
area (cL rhoL dx sL + cG sG) to T_inj that thermalStep adds to the default
row (5.551 FEEDSRC), with its exact T diagonal column; the previous loud
refusal of feed `temperature` with fullyCoupled is removed.  Reported `fcp`
states are post-feed: the corrector's pre-feed alpha/m are recovered by
subtracting dt*sL / dt*sG on the covered cells, and every frame's R5 is
replayed independently from the 17-digit reported states and `fcpface`
fluxes.

Checks:
  A  the deck runs (fullyCoupled + feed temperature accepted), feed line
     echoed, every frame R5 residual closes (normalized < 1e-7) with the
     feed conductance term; dropping the term or flipping its sign fails;
  B  the feed temperature changes the committed temperature only on the
     covered cells in the expected direction: T_inj 350 K > twin without
     the `temperature` key > T_inj 300 K on cells 0-4 (wall is 310 K), and
     the no-temperature twin replays R5 without the feed term;
  C  the local energy ledger closes with the feed term and fails without
     it; the wall-heat report matches sum kw dx (Tw - T);
  D  refusals preserved: non-positive temperature, temperature without
     thermal{}, feed momentum source with fullyCoupled still refused.
"""
import math
import re
import subprocess
import sys
import tempfile
from pathlib import Path

if len(sys.argv) != 3:
    raise SystemExit(__doc__)

EXE = sys.argv[1]
CASE = Path(sys.argv[2])
TMP = Path(tempfile.mkdtemp(prefix="chflow-feedcpl-"))

checks = 0
fails = []


def ok(name, cond, detail=""):
    global checks
    checks += 1
    if cond:
        print("ok:  ", name)
    else:
        fails.append(name)
        print("FAIL:", name, "|", detail)


def run_text(text, tag):
    p = TMP / (tag + ".dict")
    p.write_text(text)
    r = subprocess.run([EXE, str(p)], capture_output=True, text=True)
    return r.returncode, r.stdout + r.stderr


def parse_frames(text):
    frames = []
    cur = None
    for line in text.splitlines():
        if not line.startswith("[chflow] "):
            continue
        m = re.match(r"\[chflow\] t (\S+) ", line)
        if m:
            cur = {"t": float(m.group(1)), "fcp": {}, "fcpface": {},
                   "qwall": None}
            frames.append(cur)
            continue
        if cur is None:
            continue
        m = re.match(
            r"\[chflow\] fcp (\d+) alpha (\S+) m (\S+) T (\S+) "
            r"uG (\S+) uL (\S+)", line)
        if m:
            cur["fcp"][int(m.group(1))] = {
                "alpha": float(m.group(2)), "m": float(m.group(3)),
                "T": float(m.group(4)), "uG": float(m.group(5)),
                "uL": float(m.group(6))}
            continue
        m = re.match(r"\[chflow\] fcpface (\d+) F (\S+) G (\S+) vm (\S+)",
                     line)
        if m:
            cur["fcpface"][int(m.group(1))] = (
                float(m.group(2)), float(m.group(3)), float(m.group(4)))
            continue
        m = re.match(r"\[chflow\] thermal: qWall (\S+)", line)
        if m:
            cur["qwall"] = float(m.group(1))
    return frames


def scal(block, key, default=None):
    m = re.search(r"\b" + key + r"\s+([-+0-9.eE]+)", block)
    return float(m.group(1)) if m else default


def params(text):
    s = "\n".join(l.split("//")[0] for l in text.splitlines())
    pipe = re.search(r"\bpipe\s*\{(.*?)\}", s, re.S).group(1)
    fl = re.search(r"\bfluid\s*\{(.*?)\}", s, re.S).group(1)
    tm = re.search(r"\btime\s*\{(.*?)\}", s, re.S).group(1)
    th = re.search(r"\bthermal\s*\{(.*?)\}", s, re.S).group(1)
    clo = re.search(r"\bclosure\s*\{(.*?)\}", s, re.S).group(1)
    inj = re.search(r"\binj\s*\{(.*?)\}", s, re.S).group(1)
    inlet = re.search(r"\binlet\s*\{(.*?)\}", s, re.S).group(1)
    outlet = re.search(r"\boutlet\s*\{(.*?)\}", s, re.S).group(1)
    n = int(scal(pipe, "sections"))
    P = {
        "n": n, "dx": scal(pipe, "length") / n,
        "D": scal(pipe, "diameter"), "rough": scal(pipe, "roughness"),
        "rhoL": scal(fl, "rhoL"), "rhoG": scal(fl, "rhoG"),
        "cL": scal(fl, "cL"), "cG": scal(fl, "cG"),
        "gasR": scal(fl, "gasR"),
        "dt": scal(tm, "dt"), "kw": scal(th, "wallHeatTransfer", 0.0),
        "tw": scal(th, "wallTemperature", 300.0),
        "drag": scal(clo, "interfacialDrag", 0.0),
        "fFrom": scal(inj, "from", 0.0), "fTo": scal(inj, "to", 0.0),
        "liq": scal(inj, "liquidRate", 0.0),
        "gas": scal(inj, "gasRate", 0.0),
        "tInj": scal(inj, "temperature"),
        "pIn": scal(inlet, "p"), "aIn": scal(inlet, "alpha", 0.0),
        "TIn": scal(inlet, "temperature"),
        "pOut": scal(outlet, "p"), "TOut": scal(outlet, "temperature"),
    }
    P["area"] = math.pi * P["D"] ** 2 / 4.0
    # covered cells (centres in [from, to]) and the 5.519/5.551 source weights
    centers = [(i + 0.5) * P["dx"] for i in range(n)]
    cov = [P["fFrom"] <= c <= P["fTo"] for c in centers]
    L = sum(P["dx"] for i in range(n) if cov[i])
    sL = P["liq"] / (P["area"] * L)
    sG = P["gas"] * P["dx"] / (P["area"] * L)
    P["cov"] = cov
    P["sL"] = sL
    P["sG"] = sG
    P["feedK"] = [
        P["area"] * (P["cL"] * P["rhoL"] * P["dx"] * sL + P["cG"] * sG)
        if cov[i] else 0.0 for i in range(n)]
    return P


def lf(qa, qb, aL, aR):
    fpL = qb + 2.0 * qa * aL
    fpR = qb + 2.0 * qa * aR
    lam = math.sqrt(fpL * fpL + fpR * fpR + 1e-30)
    return 0.5 * (aL * (qb + qa * aL) + aR * (qb + qa * aR)) \
        - 0.5 * lam * (aR - aL)


def replay_r5(fr, prev, P, mode="full"):
    """Independent R5 residual for one frame; X is the corrected (pre-feed)
    state recovered from the post-feed reported `fcp` state; Xold is the
    previous frame's reported state; face fluxes are the reported fcpface."""
    n, dx, dt = P["n"], P["dx"], P["dt"]
    area, rhoL, cL, cG = P["area"], P["rhoL"], P["cL"], P["cG"]
    gasR = P["gasR"]
    a, m, T = [], [], []
    for i in range(n):
        d = fr["fcp"][i]
        a.append(d["alpha"] - (dt * P["sL"] if P["cov"][i] else 0.0))
        m.append(d["m"] - (dt * P["sG"] if P["cov"][i] else 0.0))
        T.append(d["T"])
    a0 = [prev["fcp"][i]["alpha"] for i in range(n)]
    m0 = [prev["fcp"][i]["m"] for i in range(n)]
    T0 = [prev["fcp"][i]["T"] for i in range(n)]
    uG0 = [prev["fcp"][i]["uG"] for i in range(n)]
    uL0 = [prev["fcp"][i]["uL"] for i in range(n)]
    uG = [fr["fcp"][i]["uG"] for i in range(n)]
    uL = [fr["fcp"][i]["uL"] for i in range(n)]

    # frozen face coefficients at Xc = Xold
    slipC = [uG0[i] - uL0[i] for i in range(n)]
    mom = mass = 0.0
    for i in range(n):
        ag = 1.0 - a0[i]
        rg = m0[i] / (ag * dx) if ag > 1e-12 else P["rhoG"]
        mom += (ag * rg * uG0[i] + a0[i] * rhoL * uL0[i]) * dx
        mass += (ag * rg + a0[i] * rhoL) * dx
    vMc = mom / mass if mass > 0 else 0.0
    mom = mass = 0.0
    rhoX = []
    for i in range(n):
        ag = max(1.0 - a[i], 1e-8)
        rg = m[i] / (ag * dx)
        rhoX.append(rg)
        mom += (ag * rg * uG[i] + a[i] * rhoL * uL[i]) * dx
        mass += (ag * rg + a[i] * rhoL) * dx
    vMt = mom / mass if mass > 0 else 0.0

    def face_slip(j):
        if j == 0:
            return slipC[0]
        if j == n:
            return slipC[n - 1]
        return 0.5 * (slipC[j - 1] + slipC[j])

    def fFaceC(j):
        qa = face_slip(j)
        qb = vMc - qa
        if j == 0:
            aL, aR = P["aIn"], a0[0]
        elif j == n:
            aL, aR = a0[n - 1], a0[n - 1]
        else:
            aL, aR = a0[j - 1], a0[j]
        return lf(qa, qb, aL, aR)

    rhoIn = P["pIn"] / (gasR * P["TIn"])
    rhoOut = P["pOut"] / (gasR * P["TOut"])
    sideL = [fFaceC(j) >= 0.0 for j in range(n + 1)]
    sideF = []
    for j in range(n + 1):
        gvC = vMc - fFaceC(j)
        if gvC >= 0.0:
            sideF.append(-1 if j == 0 else j - 1)
        else:
            sideF.append(-2 if j == n else j)
    sideG = [(sideF[j] == -1) or (j > 0 and sideF[j] == j - 1)
             for j in range(n + 1)]
    upL = [j - 1 if sideL[j] else j for j in range(n + 1)]
    upG = [j - 1 if sideG[j] else j for j in range(n + 1)]

    adv = [0.0] * n
    for j in range(n + 1):
        F, G, _ = fr["fcpface"][j]
        dG = sideF[j]
        if dG == -1:
            rhoUp = rhoIn
        elif dG == -2:
            rhoUp = rhoOut
        else:
            rhoUp = rhoX[dG]
        kL = area * rhoL * cL * abs(F)
        kG = area * cG * rhoUp * abs(G)
        for up, dn, k in ((upL[j], j if upL[j] == j - 1 else j - 1, kL),
                          (upG[j], j if upG[j] == j - 1 else j - 1, kG)):
            if dn < 0 or dn >= n:
                continue
            Tup = T[up] if 0 <= up < n else (P["TIn"] if up < 0 else P["TOut"])
            adv[dn] += k * (T[dn] - Tup)

    R, terms = [], []
    for i in range(n):
        agRaw = 1.0 - a[i]
        rhoGcap = m[i] / (agRaw * dx) if agRaw > 1e-12 else P["rhoG"]
        cap = area * dx * (a[i] * rhoL * cL + agRaw * rhoGcap * cG)
        ts = [cap / dt * (T[i] - T0[i]),
              P["kw"] * dx * (T[i] - P["tw"]),
              adv[i]]
        if mode == "full":
            ts.append(P["feedK"][i] * (T[i] - P["tInj"]))
        elif mode == "flip":
            ts.append(P["feedK"][i] * (T[i] + P["tInj"]))
        # mode "none": no feed term (the pre-5.679 residual / no-temp twin)
        R.append(sum(ts))
        terms.append(ts)
    scale = max([1.0] + [abs(v) for ts in terms for v in ts])
    return max(abs(v) for v in R) / scale, R, terms


def maxdiff(a, b, key):
    return max(abs(a["fcp"][i][key] - b["fcp"][i][key])
               for i in range(len(a["fcp"])))


def main():
    base = CASE.read_text()
    P = params(base)
    rc0, out0 = run_text(base, "base")
    ok("A: fullyCoupled deck with feed temperature runs", rc0 == 0,
       out0[-300:])
    ok("A: feed declaration echoed",
       "twoFluid feed inj from 0 to 5 liquidRate 0.002 gasRate 0.01" in out0)
    frames = parse_frames(out0)
    ok("A: five reporting frames (t=0..0.1)", len(frames) == 6,
       "frames=%d" % len(frames))

    worst = 0.0
    worstNone = 0.0
    worstFlip = 100.0
    led_full = 0.0
    led_none = 0.0
    for k in range(1, len(frames)):
        w, R, ts = replay_r5(frames[k], frames[k - 1], P, "full")
        worst = max(worst, w)
        wn, _, _ = replay_r5(frames[k], frames[k - 1], P, "none")
        worstNone = max(worstNone, wn)
        wf, _, _ = replay_r5(frames[k], frames[k - 1], P, "flip")
        worstFlip = min(worstFlip, wf)
        # local energy ledger: storage + wall + advection + feed = 0
        # (telescoping advection is cellwise; the global adv sum is 0 when
        # all boundaries carry T=300 and no flow crosses)
        store = sum(ts[k2][0] for k2 in range(P["n"]))
        wall = sum(ts[k2][1] for k2 in range(P["n"]))
        advs = sum(ts[k2][2] for k2 in range(P["n"]))
        feed = sum(ts[k2][3] for k2 in range(P["n"]))
        sc = max(1.0, abs(store), abs(wall), abs(advs), abs(feed))
        led_full = max(led_full, abs(store + wall + advs + feed) / sc)
        # without the feed term the ledger leaves the feed heat unaccounted
        led_none = max(led_none, abs(store + wall + advs) / sc)
    ok("A: R5 with feed conductance closes every frame (max %.3e)"
       % worst, worst < 1e-7)
    ok("A: dropping the feed term fails R5 (max %.3e)" % worstNone,
       worstNone > 1e-3, "worstNone=%.3e" % worstNone)
    ok("A: flipping the feed sign fails R5 (min %.3e)" % worstFlip,
       worstFlip > 1e-1, "worstFlip=%.3e" % worstFlip)
    ok("C: energy ledger with feed closes (max %.3e)" % led_full,
       led_full < 1e-7)
    ok("C: ledger without feed fails (max %.3e)" % led_none,
       led_none > 1e-3, "led_none=%.3e" % led_none)

    # wall-heat report matches sum kw dx (Tw - T) in the last frame
    last = frames[-1]
    qw = sum(P["kw"] * P["dx"] * (P["tw"] - last["fcp"][i]["T"])
             for i in range(P["n"]))
    ok("C: qWall report matches committed temperatures (%.3e)"
       % abs(last["qwall"] - qw), abs(last["qwall"] - qw) < 1e-2,
       "report=%.6f replay=%.6f" % (last["qwall"], qw))

    # ---- B. temperature twins --------------------------------------------
    print("Part B: feed temperature direction and no-temperature twin")
    noT = re.sub(r"\n\s*temperature 350;", "", base)
    rcN, outN = run_text(noT, "noT")
    ok("B: no-temperature twin runs", rcN == 0, outN[-200:])
    frN = parse_frames(outN)
    ok("B: no-temperature twin has no feed temperature term",
       "temperature" not in re.search(r"\binj\s*\{(.*?)\}",
                                      noT, re.S).group(1))
    # its R5 replays without the feed term
    wN = 0.0
    for k in range(1, len(frN)):
        w, _, _ = replay_r5(frN[k], frN[k - 1], P, "none")
        wN = max(wN, w)
    ok("B: no-temperature twin R5 closes without feed term (max %.3e)" % wN,
       wN < 1e-7)
    t350 = re.search(r"\n\s*temperature 350;", base).group(0)
    cold = base.replace(t350, "\n        temperature 250;")
    rcC, outC = run_text(cold, "cold")
    ok("B: cold-feed (250 K) twin runs", rcC == 0, outC[-200:])
    frC = parse_frames(outC)
    dCovered = []
    dUncovered = []
    for i in range(P["n"]):
        d = last["fcp"][i]["T"] - frN[-1]["fcp"][i]["T"]
        (dCovered if P["cov"][i] else dUncovered).append(d)
    dCold = max(frN[-1]["fcp"][i]["T"] - frC[-1]["fcp"][i]["T"]
                for i in range(P["n"]) if P["cov"][i])
    ok("B: 350 K feed raises covered-cell T above no-temperature twin "
       "(min %.4f K, max %.4f K)" % (min(dCovered), max(dCovered)),
       min(dCovered) > 0.01)
    ok("B: unheated twin hotter than 250 K feed on covered cells (max %.4f K)"
       % dCold, dCold > 0.01)
    ok("B: feed-temperature effect stays localised (uncovered |dT| < covered"
       " min)", max(abs(v) for v in dUncovered) < min(dCovered),
       "uncov_max=%.4f cov_min=%.4f" % (max(abs(v) for v in dUncovered),
                                       min(dCovered)))

    # ---- D. preserved refusals -------------------------------------------
    print("Part D: preserved loud refusals")
    def expect_fatal(tag, txt, needle):
        rc, out = run_text(txt, "rej_" + tag)
        ok("D: %s refused (%r)" % (tag, needle),
           rc != 0 and needle in out, out[-200:])
    expect_fatal("zero temperature", base.replace("temperature 350;",
                                                  "temperature 0;"),
                 "temperature must be positive")
    expect_fatal("negative temperature", base.replace("temperature 350;",
                                                      "temperature -5;"),
                 "temperature must be positive")
    noTherm = re.sub(r"\nthermal\s*\{[^}]*\}\n", "\n", base)
    expect_fatal("temperature without thermal{}", noTherm,
                 "needs thermal{}")
    mom = base.replace("temperature 350;",
                       "temperature 350;\n        liquidVelocity 1.0;")
    expect_fatal("feed momentum with fullyCoupled", mom,
                 "momentum source conflicts with sixEquation")

    print("")
    print("checks: %d, failures: %d" % (checks, len(fails)))
    if fails:
        raise SystemExit(1)
    print("ALL GREEN")


if __name__ == "__main__":
    main()
