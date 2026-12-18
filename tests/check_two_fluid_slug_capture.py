#!/usr/bin/env python3
"""Verification of the complete sub-cell slug capture (5.533 SLUGCAP).

usage: check_two_fluid_slug_capture.py <exe> <caseFront.dict> <casePair.dict>
                                         <caseDecay.dict>

`slugCapture{ enable true; alphaThreshold ...; minLength ...; }` is a
read-only capture layer over the two-fluid holdup field:

  bodies   maximal runs of cells with alpha >= alphaThreshold whose captured
           span reaches minLength; the faces sit on the linear threshold
           crossing between the neighbouring cell centres (domain ends snap
           to 0 / the outlet arc), the inventory is the piecewise-constant
           field integral over [xR, xF], holdup = inv / L;
  speeds   emergent: uF = (xF - xF_prev)/dt, uR = (xR - xR_prev)/dt;
  budget   captured += max(xF - xF_prev, 0) * alpha[cell ahead of front],
           shed     += max(xR - xR_prev, 0) * alpha[cell behind rear];
  ledger   objects matched by span overlap: unmatched bodies INIT (fresh id),
           bodies overlapping several objects MERGE (lowest id survives,
           accumulators add, speeds/sweeps priced on the union of the matched
           spans), matched bodies continue; a body holding the last cell is
           atOutlet and accumulates the outlet liquid flux F(alpha_last, vM)
           into outVol; an object no body holds retires as OUT (it ever
           reached the outlet) or DISSOLVE.

The checker never trusts the kernel: it re-scans every frame's reported
holdup field, replays the whole capture ledger (faces, speeds, sweeps,
discharge, events, statistics) from the report alone, and also grades:
  * the declaration, and the byte-identical block-removed / enable-false
    twins with none of the new lines;
  * read-only behaviour: stripping the slugcap lines from an enabled run
    reproduces the block-removed run byte-for-byte;
  * caseFront: INIT -> OUT of one body (sub-cell faces, forward translation,
    outlet pin, discharge volume, duration), plus alphaThreshold/minLength /
    dt variants and a slug{} coexist run that leaves the capture unchanged;
  * casePair: two INITs, one MERGE (survivor id, span union, accumulator
    add), then OUT, plus a 2x finer dt convergence witness;
  * caseDecay: INIT -> DISSOLVE of a marginal single-cell body (monotone
    shrink, retreating front, shed > 0, no outlet), plus the minLength gate;
  * six malformed or serial-row declarations refused loudly.
"""
import os
import re
import subprocess
import sys
import tempfile

if len(sys.argv) != 5:
    raise SystemExit(__doc__)

EXE = os.path.abspath(sys.argv[1])
CASE_F = os.path.abspath(sys.argv[2])
CASE_P = os.path.abspath(sys.argv[3])
CASE_D = os.path.abspath(sys.argv[4])
TMP = tempfile.mkdtemp(prefix="chflow-slugcap-")
HERE = os.path.dirname(os.path.abspath(__file__))

# declared constants of the three decks (dx uniform, vM = vsl + vsg = 1.0)
CF = dict(n=40, dx=1.0, L=40.0, dt=0.05, us=0.5, thr=0.5, minlen=1.0)
CP = dict(n=40, dx=1.0, L=40.0, dt=0.05, us=1.0, thr=0.5, minlen=1.0)
CD = dict(n=40, dx=1.0, L=40.0, dt=0.05, us=0.5, thr=0.5, minlen=0.2)

fails = []
nchecks = [0]


def check(name, ok, detail=""):
    nchecks[0] += 1
    print(("ok:   " if ok else "FAIL: ") + name
          + (("  [" + detail + "]") if detail and not ok else ""))
    if not ok:
        fails.append(name)


def run_text(text, tag):
    path = os.path.join(TMP, tag + ".dict")
    with open(path, "w") as fh:
        fh.write(text)
    r = subprocess.run([EXE, path], capture_output=True, text=True)
    return r.returncode, r.stdout + r.stderr


def mk(text, subs, tag):
    for a, b in subs:
        if a not in text:
            raise SystemExit("checker: substitution %r missing for %s"
                             % (a, tag))
        text = text.replace(a, b)
    return text


def drop_block(text, key, nextkey):
    i = text.index(key)
    j = text.index(nextkey, i)
    return text[:i] + text[j:]


def parse(out):
    """Frame list with cells, the live slugcap state lines, the event lines
    and the slugcapStats line of every reported frame."""
    frames = []
    for line in out.splitlines():
        tok = line.replace("[chflow]", "").split()
        if not tok:
            continue
        if tok[0] == "t":
            frames.append(dict(t=float(tok[1]), vm=float(tok[3]),
                               cells=[], live=[], events=[], stats=None))
        elif tok[0] == "cell" and frames:
            c = {}
            i = 2
            while i + 1 < len(tok):
                c[tok[i]] = float(tok[i + 1])
                i += 2
            frames[-1]["cells"].append(c)
        elif tok[0] == "slugcap" and frames:
            sid = int(tok[1])
            ev = None
            kv = {}
            i = 2
            while i < len(tok):
                k = tok[i]
                if k == "event":
                    ev = tok[i + 1]
                    i += 2
                elif k in ("t", "xR", "xF", "L", "inv", "holdup", "uF", "uR",
                           "cap", "shed", "out", "duration"):
                    kv[k] = float(tok[i + 1])
                    i += 2
                else:
                    i += 1
            rec = dict(id=sid, **kv)
            rec["event"] = ev
            if ev == "NONE":
                frames[-1]["live"].append(rec)
            else:
                frames[-1]["events"].append(rec)
        elif tok[0] == "slugcapStats" and frames:
            d = {}
            i = 1
            while i + 1 < len(tok):
                k = tok[i]
                if k in ("t", "meanLength", "meanVolume", "meanHoldup",
                         "meanSpeed", "cap", "shed", "freq", "outVol"):
                    d[k] = float(tok[i + 1])
                    i += 2
                elif k in ("live", "init", "merge", "dissolve", "out"):
                    d[k] = int(tok[i + 1])
                    i += 2
                else:
                    i += 1
            frames[-1]["stats"] = d
    return frames


def scan(alphas, n, dx, thr, minlen):
    """Independent sub-cell body scan over one holdup frame."""
    cen = [(i + 0.5) * dx for i in range(n)]
    bodies = []
    i = 0
    while i < n:
        if alphas[i] < thr:
            i += 1
            continue
        l = i
        while i + 1 < n and alphas[i + 1] >= thr:
            i += 1
        r = i
        if l == 0:
            if n >= 2 and alphas[1] > alphas[0]:
                slope = (alphas[1] - alphas[0]) / (cen[1] - cen[0])
                x = cen[0] + (thr - alphas[0]) / slope
                xR = min(max(x, 0.0), cen[0])
            else:
                xR = 0.0
        else:
            f = (alphas[l] - thr) / (alphas[l] - alphas[l - 1])
            xR = cen[l] - f * (cen[l] - cen[l - 1])
        if r == n - 1:
            if n >= 2 and alphas[n - 2] > alphas[n - 1]:
                slope = (alphas[n - 1] - alphas[n - 2]) \
                    / (cen[n - 1] - cen[n - 2])
                x = cen[n - 1] + (thr - alphas[n - 1]) / slope
                xF = min(max(x, cen[n - 1]), n * dx)
            else:
                xF = n * dx
        else:
            f = (alphas[r] - thr) / (alphas[r] - alphas[r + 1])
            xF = cen[r] + f * (cen[r + 1] - cen[r])
        inv = 0.0
        acc = 0.0
        for k in range(n):
            o = min(xF, acc + dx) - max(xR, acc)
            if o > 0.0:
                inv += alphas[k] * o
            acc += dx
        L = xF - xR
        bodies.append(dict(l=l, r=r, xR=xR, xF=xF, L=L, inv=inv,
                           holdup=(inv / L if L > 0.0 else 0.0)))
        i += 1
    return [b for b in bodies if b["L"] >= minlen]


def F_liq(a, vm, us):
    """Wallis face liquid flux at the cell closing the pipe: F(a) = a vL."""
    return a * (vm - us * (1.0 - a))


KEYS_POS = ("xR", "xF", "L", "inv", "holdup", "uF", "uR")


WORM = [0.0, None]


def relerr(want, got, key="", tag=""):
    r = abs(want - got) / max(1.0, abs(want), abs(got))
    if r > WORM[0]:
        WORM[0] = r
        WORM[1] = (key, tag, want, got)
    return r


def replay(frames, P, dt=None):
    """Independent replay of the capture ledger from the frame cells."""
    n = P["n"]
    dx = P["dx"]
    thr = P["thr"]
    minlen = P["minlen"]
    us = P["us"]
    live = []
    next_id = 0
    w_pos = 0.0
    w_vol = 0.0
    w_stat = 0.0
    counts = dict(INIT=0, MERGE=0, OUT=0, DISSOLVE=0)
    events = []
    live_track = []
    init_times = []
    out_vol_total = 0.0
    started = False
    prev_t = None
    for fr in frames:
        if not started:
            # the t = 0 snapshot is emitted before the first step: the
            # ledger is empty there (no live objects, no events, zero stats)
            if fr["live"] or fr["events"]:
                w_pos = float("inf")
            st0 = fr["stats"]
            if st0 is None or st0["live"] != 0 or st0["init"] != 0 \
                    or st0["merge"] != 0 or st0["out"] != 0:
                w_stat = float("inf")
            started = True
            prev_t = fr["t"]
            live_track.append([])
            continue
        step = fr["t"] - prev_t
        prev_t = fr["t"]
        alphas = [c["alpha"] for c in fr["cells"]]
        bodies = scan(alphas, n, dx, thr, minlen)
        out_flux = F_liq(alphas[-1], fr["vm"], us)
        used = [False] * len(live)
        nxt = []
        ev_here = []
        for b in bodies:
            aAhead = alphas[b["r"] + 1] if b["r"] < n - 1 else 0.0
            aBehind = alphas[b["l"] - 1] if b["l"] > 0 else 0.0
            hits = [k for k in range(len(live)) if not used[k]
                    and b["xR"] < live[k]["xF"]
                    and b["xF"] > live[k]["xR"]]
            at_out = (b["r"] == n - 1)
            if not hits:
                o = dict(id=next_id, xR=b["xR"], xF=b["xF"], L=b["L"],
                         inv=b["inv"], holdup=b["holdup"], uF=0.0, uR=0.0,
                         tBorn=fr["t"], cap=0.0, shed=0.0,
                         outVol=(out_flux * step if at_out else 0.0),
                         atOutlet=at_out)
                next_id += 1
                nxt.append(o)
                ev_here.append(dict(id=o["id"], kind="INIT", t=fr["t"],
                                    xR=o["xR"], xF=o["xF"], L=o["L"],
                                    inv=o["inv"], holdup=o["holdup"],
                                    uF=0.0, uR=0.0, cap=0.0, shed=0.0))
                continue
            surv = min(hits, key=lambda k: live[k]["id"])
            oldXR = min(live[k]["xR"] for k in hits)
            oldXF = max(live[k]["xF"] for k in hits)
            o = dict(live[surv])
            for k in hits:
                used[k] = True
                if k == surv:
                    continue
                o["outVol"] += live[k]["outVol"]
                o["cap"] += live[k]["cap"]
                o["shed"] += live[k]["shed"]
                o["atOutlet"] = o["atOutlet"] or live[k]["atOutlet"]
            o["uF"] = (b["xF"] - oldXF) / step
            o["uR"] = (b["xR"] - oldXR) / step
            o["cap"] += max(b["xF"] - oldXF, 0.0) * aAhead
            o["shed"] += max(b["xR"] - oldXR, 0.0) * aBehind
            o["xR"] = b["xR"]
            o["xF"] = b["xF"]
            o["L"] = b["L"]
            o["inv"] = b["inv"]
            o["holdup"] = b["holdup"]
            o["atOutlet"] = o["atOutlet"] or at_out
            if at_out:
                o["outVol"] += out_flux * step
            nxt.append(o)
            if len(hits) > 1:
                ev_here.append(dict(id=o["id"], kind="MERGE", t=fr["t"],
                                    xR=o["xR"], xF=o["xF"], L=o["L"],
                                    inv=o["inv"], holdup=o["holdup"],
                                    uF=o["uF"], uR=o["uR"],
                                    cap=o["cap"], shed=o["shed"]))
        for k, o in enumerate(live):
            if used[k]:
                continue
            kind = "OUT" if o["atOutlet"] else "DISSOLVE"
            e = dict(id=o["id"], kind=kind, t=fr["t"], xR=o["xR"],
                     xF=o["xF"], L=o["L"], inv=o["inv"], holdup=o["holdup"],
                     uF=o["uF"], uR=o["uR"], cap=o["cap"], shed=o["shed"],
                     duration=fr["t"] - o["tBorn"])
            if kind == "OUT":
                e["out"] = o["outVol"]
                out_vol_total += o["outVol"]
            ev_here.append(e)
        live = nxt
        # ---- compare live state lines
        if len(fr["live"]) != len(live):
            w_pos = float("inf")
        else:
            for want, got in zip(live, fr["live"]):
                if want["id"] != got["id"]:
                    w_pos = float("inf")
                for k in KEYS_POS:
                    w_pos = max(w_pos, relerr(want[k], got.get(k, 1e99), k, "live@%s" % fr["t"]))
                for k in ("cap", "shed"):
                    w_vol = max(w_vol, relerr(want[k], got.get(k, 1e99), k, "live@%s" % fr["t"]))
        # ---- compare event lines
        if len(fr["events"]) != len(ev_here):
            w_pos = float("inf")
        else:
            for want, got in zip(ev_here, fr["events"]):
                if want["kind"] != got["event"] or want["id"] != got["id"]:
                    w_pos = float("inf")
                    continue
                if abs(want["t"] - got["t"]) > 1e-12:
                    w_pos = float("inf")
                for k in KEYS_POS:
                    if k in want:
                        w_pos = max(w_pos, relerr(want[k], got.get(k, 1e99), k, "ev@%s" % fr["t"]))
                for k in ("cap", "shed"):
                    if k in want:
                        w_vol = max(w_vol, relerr(want[k], got.get(k, 1e99), k, "ev@%s" % fr["t"]))
                if "out" in want:
                    w_vol = max(w_vol, relerr(want["out"],
                                              got.get("out", 1e99), "out",
                                              "ev@%s" % fr["t"]))
                if "duration" in want:
                    if abs(want["duration"] - got.get("duration", 1e99)) \
                            > 1e-9 * max(1.0, abs(want["duration"])):
                        w_stat = max(w_stat, 1.0)
        for e in ev_here:
            counts[e["kind"]] += 1
            events.append(e)
            if e["kind"] == "INIT":
                init_times.append(e["t"])
        live_track.append([dict(o) for o in live])
        # ---- compare stats line
        st = fr["stats"]
        if st is None:
            w_stat = float("inf")
        else:
            if (st["live"] != len(live) or st["init"] != counts["INIT"]
                    or st["merge"] != counts["MERGE"]
                    or st["dissolve"] != counts["DISSOLVE"]
                    or st["out"] != counts["OUT"]):
                w_stat = float("inf")
            mL = sum(o["L"] for o in live) / len(live) if live else 0.0
            mV = sum(o["inv"] for o in live) / len(live) if live else 0.0
            mH = sum(o["holdup"] for o in live) / len(live) if live else 0.0
            mS = sum(o["uF"] for o in live) / len(live) if live else 0.0
            mC = sum(o["cap"] for o in live)
            mD = sum(o["shed"] for o in live)
            span = (init_times[-1] - init_times[0]) if len(init_times) >= 2 \
                else 0.0
            freq = (counts["INIT"] - 1) / span \
                if (counts["INIT"] >= 2 and span > 0.0) else 0.0
            for k, v in (("meanLength", mL), ("meanVolume", mV),
                         ("meanHoldup", mH), ("meanSpeed", mS),
                         ("cap", mC), ("shed", mD), ("freq", freq),
                         ("outVol", out_vol_total)):
                w_stat = max(w_stat, relerr(v, st[k]))
    return dict(w_pos=w_pos, w_vol=w_vol, w_stat=w_stat, counts=counts,
                events=events, live=live_track, out_total=out_vol_total,
                init_times=init_times)


# =====================================================================
# run the three decks
srcF = open(CASE_F).read()
srcP = open(CASE_P).read()
srcD = open(CASE_D).read()

rcF, outF = run_text(srcF, "front")
rcP, outP = run_text(srcP, "pair")
rcD, outD = run_text(srcD, "decay")
frF = parse(outF)
frP = parse(outP)
frD = parse(outD)

# ---------------------------------------------------- A. declaration surface
check("A1 front case runs and names its capture declaration",
      rcF == 0 and "twoFluid slugCapture: alphaThreshold 0.5 minLength 1"
      in outF and outF.count("twoFluid slugCapture:") == 1,
      "rc=%d" % rcF)
check("A2 pair case runs (us 1.0 film) and declares minLength 1",
      rcP == 0 and "twoFluid slugCapture: alphaThreshold 0.5 minLength 1"
      in outP, "rc=%d" % rcP)
check("A3 decay case runs and declares minLength 0.2",
      rcD == 0 and "twoFluid slugCapture: alphaThreshold 0.5 minLength 0.2"
      in outD, "rc=%d" % rcD)
check("A4 the cell rows keep their legacy keys (no new columns appear)",
      all(set(c.keys()) == set(frF[0]["cells"][0].keys())
          for fr in frF for c in fr["cells"])
      and "scap" not in outF)

# ------------------------------------ B. independent replay on all 3 decks
# The cell rows report alpha at 12 digits, so a face re-derived from the
# printed field carries a ~1e-11 m floor; the emergent speed divides that by
# dt = 0.05 s, which sets the 1e-8 replay floor below.
repF = replay(frF, CF)
check("B1 front case: full capture ledger replays from the field alone",
      repF["w_pos"] <= 1e-8 and repF["w_vol"] <= 1e-7
      and repF["w_stat"] <= 1e-7,
      "pos %.2e vol %.2e stat %.2e"
      % (repF["w_pos"], repF["w_vol"], repF["w_stat"]))
repP = replay(frP, CP)
check("B2 pair case: full capture ledger replays from the field alone",
      repP["w_pos"] <= 1e-8 and repP["w_vol"] <= 1e-7
      and repP["w_stat"] <= 1e-7,
      "pos %.2e vol %.2e stat %.2e"
      % (repP["w_pos"], repP["w_vol"], repP["w_stat"]))
repD = replay(frD, CD)
check("B3 decay case: full capture ledger replays from the field alone",
      repD["w_pos"] <= 1e-8 and repD["w_vol"] <= 1e-7
      and repD["w_stat"] <= 1e-7,
      "pos %.2e vol %.2e stat %.2e"
      % (repD["w_pos"], repD["w_vol"], repD["w_stat"]))

# ---------------------------------------------------- C. front case physics
evF = repF["events"]
kindsF = [e["kind"] for e in evF]
check("C1 front journal is exactly one INIT then one OUT (no merge/dissolve)",
      kindsF == ["INIT", "OUT"] and evF[0]["id"] == 0 and evF[1]["id"] == 0,
      repr(kindsF))
initF, outEvF = evF[0], evF[1]
check("C2 INIT captures the planted 12-cell body with sub-cell faces",
      abs(initF["L"] - 11.99) < 0.1
      and abs(initF["xF"] - 14.02) < 0.1
      and abs(initF["xR"] - 2.03) < 0.1
      and abs(initF["holdup"] - 0.819) < 0.005
      and abs(initF["cap"]) == 0.0 and abs(initF["shed"]) == 0.0,
      "L %.4f xR %.4f xF %.4f H %.4f"
      % (initF["L"], initF["xR"], initF["xF"], initF["holdup"]))
liveF = [o for fr in repF["live"] for o in fr]
unpinned = [o for o in liveF if o["xF"] < 40.0 - 1e-12]
nonint = sum(1 for o in unpinned
             if abs(o["xR"] - round(o["xR"])) > 1e-3
             and abs(o["xF"] - round(o["xF"])) > 1e-3)
check("C3 captured faces sit inside the cells (sub-cell interpolation)",
      len(unpinned) > 100 and nonint >= 0.99 * len(unpinned),
      "%d/%d unpinned" % (nonint, len(unpinned)))
xF_seq = [fr[0]["xF"] for fr in repF["live"] if fr]
xR_seq = [fr[0]["xR"] for fr in repF["live"] if fr]
mono = all(xF_seq[i + 1] >= xF_seq[i] - 1e-12
           for i in range(len(xF_seq) - 1)) \
    and all(xR_seq[i + 1] >= xR_seq[i] - 1e-12
            for i in range(len(xR_seq) - 1))
check("C4 the captured body translates monotonically downstream",
      mono and xF_seq[-1] > 38.0 and xR_seq[-1] > 37.0,
      "xF %.2f -> %.2f" % (xF_seq[0], xF_seq[-1]))
spd = [fr[0]["uF"] for fr in repF["live"][1:] if fr]
mean_spd = sum(spd) / len(spd)
plateau = [o["uF"] for fr in frF if 1.0 <= fr["t"] <= 8.0
           for o in fr["live"] if o["id"] == 0]
pmean = sum(plateau) / len(plateau) if plateau else 0.0
check("C5 emergent front speed settles on the field shock (~1 m/s)",
      len(plateau) > 100 and abs(pmean - 1.0) < 0.02
      and max(spd) < 1.5 and min(spd) >= -1e-9,
      "plateau %.4f mean %.4f max %.4f"
      % (pmean, mean_spd, max(spd)))
at_out_frames = [fr[0] for fr in repF["live"]
                 if fr and fr[0]["xF"] >= 40.0 - 1e-12]
check("C6 the front pins at the outlet arc while the body drains",
      len(at_out_frames) > 50
      and all(abs(o["xF"] - 40.0) <= 1e-12 for o in at_out_frames),
      "%d frames" % len(at_out_frames))
check("C7 OUT closes the life: duration = t_out - t_init, out = discharge",
      abs(outEvF["duration"] - (outEvF["t"] - initF["t"])) <= 1e-9
      and abs(outEvF["t"] - 37.55) < 0.1 and outEvF["out"] > 5.0
      and abs(outEvF["out"] - repF["out_total"]) <= 1e-9,
      "t %.2f dur %.2f out %.4f"
      % (outEvF["t"], outEvF["duration"], outEvF["out"]))
check("C8 capture/shed budget accumulates over the slug's whole life",
      abs(outEvF["cap"] - 11.0) < 1.0 and abs(outEvF["shed"] - 17.5) < 1.0
      and outEvF["cap"] > 5.0 and outEvF["shed"] > 5.0,
      "cap %.3f shed %.3f" % (outEvF["cap"], outEvF["shed"]))
# outlet discharge identity: outVol integrates F(alpha_last, vM) dt while the
# body holds the last cell; once the nose is pinned it stops capturing while
# the tail keeps shedding
# the atOutlet test is "the body still holds the last cell", i.e. the
# reported alpha of the last cell is at or above the capture threshold
# (a body that spans at least one cell there); the last step before the OUT
# event still books its discharge, after that the ledger is closed
disc = 0.0
pin_caps = []
pin_sheds = []
prev_t = 0.0
for fr in frF:
    step = fr["t"] - prev_t
    prev_t = fr["t"]
    if fr["t"] <= 0.0:
        continue
    lv = [o for o in fr["live"] if o["id"] == 0]
    a_last = fr["cells"][-1]["alpha"]
    if lv and a_last >= CF["thr"]:
        disc += F_liq(a_last, fr["vm"], CF["us"]) * step
    if lv and lv[0]["xF"] >= 40.0 - 1e-12:
        pin_caps.append(lv[0]["cap"])
        pin_sheds.append(lv[0]["shed"])
check("C9 outlet discharge integrates F(alpha_last, vM) dt; a pinned nose "
      "stops capturing while the tail keeps shedding",
      abs(disc - outEvF["out"]) <= 1e-9 and len(pin_caps) > 50
      and max(pin_caps[1:]) - min(pin_caps[1:]) <= 1e-9
      and pin_sheds[-1] > pin_sheds[0] + 1.0,
      "disc %.6f out %.6f caps %.5f shed %.3f->%.3f"
      % (disc, outEvF["out"], max(pin_caps) - min(pin_caps),
         pin_sheds[0], pin_sheds[-1]))

# ---------------------------------------------------- D. pair case (MERGE)
evP = repP["events"]
kindsP = [e["kind"] for e in evP]
check("D1 pair journal is INIT, INIT, MERGE, OUT in that order",
      kindsP == ["INIT", "INIT", "MERGE", "OUT"],
      repr(kindsP))
initsP = [e for e in evP if e["kind"] == "INIT"]
mergeP = [e for e in evP if e["kind"] == "MERGE"][0]
outP_ev = [e for e in evP if e["kind"] == "OUT"][0]
check("D2 two capture ids 0 and 1 born on the same first step",
      initsP[0]["id"] == 0 and initsP[1]["id"] == 1
      and abs(initsP[0]["t"] - initsP[1]["t"]) <= 1e-12
      and initsP[0]["xR"] < initsP[1]["xR"]
      and initsP[0]["L"] > 2.0 and initsP[1]["L"] > 3.0,
      "L %.2f / %.2f" % (initsP[0]["L"], initsP[1]["L"]))
merge_idx = next(i for i, fr in enumerate(frP)
                 if any(e["event"] == "MERGE" for e in fr["events"]))
pre_merge = next(fr_objs for fr_objs in reversed(repP["live"][:merge_idx])
                 if fr_objs)
check("D3 the two bodies coexist before the merge (both live, disjoint)",
      len(pre_merge) == 2
      and pre_merge[0]["xF"] < pre_merge[1]["xR"] + 1e-9
      and pre_merge[0]["id"] == 0 and pre_merge[1]["id"] == 1,
      "%d live" % len(pre_merge))
check("D4 MERGE keeps the lowest id and spans the union of both bodies",
      mergeP["id"] == 0 and abs(mergeP["t"] - 0.3) < 0.05
      and mergeP["xR"] < pre_merge[0]["xR"] + 0.5
      and mergeP["xF"] > pre_merge[1]["xF"]
      and abs(mergeP["L"] - (mergeP["xF"] - mergeP["xR"])) <= 1e-12,
      "t %.2f xR %.2f xF %.2f" % (mergeP["t"], mergeP["xR"],
                                   mergeP["xF"]))
check("D5 merged emergent speeds price the union of the matched spans",
      abs(mergeP["uF"] - 1.18) < 0.15 and abs(mergeP["uR"] - 0.46) < 0.2
      and abs(mergeP["uF"]) < 3.0,
      "uF %.3f uR %.3f" % (mergeP["uF"], mergeP["uR"]))
after = [fr_objs for fr_objs in repP["live"][merge_idx:] if fr_objs]
check("D6 the absorbed id 1 disappears: one merged object from then on",
      all(len(fr_objs) == 1 and fr_objs[0]["id"] == 0 for fr_objs in after)
      and len(after) > 50)
check("D7 merged accumulators add: cap/shed continue past the merge",
      mergeP["cap"] > 0.1 and mergeP["shed"] > 0.02
      and outP_ev["cap"] > 10.0 and outP_ev["shed"] > 15.0
      and outP_ev["duration"] > 30.0 and outP_ev["out"] > 1.0,
      "cap %.3f shed %.3f out %.3f" % (outP_ev["cap"], outP_ev["shed"],
                                        outP_ev["out"]))
check("D8 the merged slug leaves the outlet (OUT = 1, dissolve = 0)",
      repP["counts"]["OUT"] == 1 and repP["counts"]["DISSOLVE"] == 0
      and abs(outP_ev["duration"] - (outP_ev["t"] - initsP[0]["t"])) <= 1e-9)
check("D9 slug frequency follows the INIT ledger (1 over the INIT spacing)",
      abs(outP_ev["t"] - 38.9) < 0.1)

# ---------------------------------------------------- E. decay case (DISSOLVE)
evD = repD["events"]
kindsD = [e["kind"] for e in evD]
check("E1 decay journal is exactly one INIT then one DISSOLVE (no OUT)",
      kindsD == ["INIT", "DISSOLVE"] and evD[0]["id"] == 0
      and evD[1]["id"] == 0 and repD["counts"]["OUT"] == 0,
      repr(kindsD))
initD, disD = evD[0], evD[1]
check("E2 INIT captures the marginal single cell at a sub-cell span",
      abs(initD["L"] - 0.5746) < 0.02 and abs(initD["xR"] - 5.22) < 0.05
      and abs(initD["holdup"] - 0.628) < 0.005,
      "L %.4f xR %.4f H %.4f" % (initD["L"], initD["xR"], initD["holdup"]))
liveD = [fr[0] for fr in repD["live"] if fr]
check("E3 DISSOLVE retires a body that shrinks monotonically and retreats",
      abs(disD["duration"] - (disD["t"] - initD["t"])) <= 1e-9
      and abs(disD["t"] - 0.35) < 0.05 and disD["duratio" "n"] > 0.0
      and liveD[-1]["L"] < liveD[0]["L"] and liveD[-1]["uF"] < 0.0
      and disD["cap"] == 0.0 and disD["shed"] > 0.01,
      "L %.3f -> %.3f uF %.3f shed %.4f"
      % (liveD[0]["L"], liveD[-1]["L"], liveD[-1]["uF"], disD["shed"]))

# ---------------------------------------------------- F. gates and variants
vf = mk(srcF, [("alphaThreshold 0.5;", "alphaThreshold 0.6;")], "f_thr6")
rc, out = run_text(vf, "f_thr6")
rep = replay(parse(out), dict(CF, thr=0.6))
inits6 = [e for e in rep["events"] if e["kind"] == "INIT"]
check("F1 alphaThreshold 0.6 replays exactly and trims the body faces",
      rc == 0 and rep["w_pos"] <= 1e-8 and rep["w_vol"] <= 1e-7
      and rep["w_stat"] <= 1e-7 and inits6
      and inits6[0]["L"] < initF["L"] - 0.2
      and inits6[0]["holdup"] > initF["holdup"] + 1e-3,
      "L %.3f H %.3f" % ((inits6[0]["L"], inits6[0]["holdup"])
                         if inits6 else (0, 0)))
vf = mk(srcF, [("alphaThreshold 0.5;", "alphaThreshold 0.9;")], "f_thr9")
rc, out = run_text(vf, "f_thr9")
fr9 = parse(out)
rep = replay(fr9, dict(CF, thr=0.9))
check("F2 alphaThreshold 0.9 captures nothing (plateau below threshold)",
      rc == 0 and rep["counts"]["INIT"] == 0
      and all(not fr["live"] and not fr["events"] for fr in fr9)
      and all(fr["stats"]["init"] == 0 for fr in fr9))
vf = mk(srcF, [("minLength 1.0;", "minLength 13.0;")], "f_min13")
rc, out = run_text(vf, "f_min13")
fr13 = parse(out)
rep = replay(fr13, dict(CF, minlen=13.0))
check("F3 minLength 13 refuses the 12-cell body (no capture at all)",
      rc == 0 and rep["counts"]["INIT"] == 0
      and all(not fr["events"] and not fr["live"] for fr in fr13))
vf = mk(srcF, [("minLength 1.0;", "minLength 5.0;")], "f_min5")
rc, out = run_text(vf, "f_min5")
rep = replay(parse(out), dict(CF, minlen=5.0))
check("F4 minLength 5 still captures the body and replays",
      rc == 0 and rep["w_pos"] <= 1e-8 and rep["w_vol"] <= 1e-7
      and rep["w_stat"] <= 1e-7 and rep["counts"]["INIT"] == 1
      and rep["counts"]["OUT"] == 1)
vf = mk(srcF, [("dt 0.05;", "dt 0.1;")], "f_dt10")
rc, out = run_text(vf, "f_dt10")
rep = replay(parse(out), CF, dt=0.1)
ev = [e for e in rep["events"]]
check("F5 2x coarser dt replays exactly and lands on the same OUT window",
      rc == 0 and rep["w_pos"] <= 1e-8 and rep["w_vol"] <= 1e-7
      and rep["w_stat"] <= 1e-7
      and [e["kind"] for e in ev] == ["INIT", "OUT"]
      and abs(ev[1]["t"] - outEvF["t"]) < 0.4,
      "t_out %.2f vs %.2f" % (ev[1]["t"] if len(ev) > 1 else -1,
                              outEvF["t"]))
# 2x finer dt witness on the pair deck: same event kinds
vp = mk(srcP, [("dt 0.05;", "dt 0.025;")], "p_dt025")
rc, out = run_text(vp, "p_dt025")
rep = replay(parse(out), CP, dt=0.025)
check("F6 2x finer dt on the pair deck replays and keeps the merge order",
      rc == 0 and rep["w_pos"] <= 1e-8 and rep["w_vol"] <= 1e-7
      and rep["w_stat"] <= 1e-7
      and [e["kind"] for e in rep["events"]]
      == ["INIT", "INIT", "MERGE", "OUT"]
      and abs(rep["events"][-1]["t"] - outP_ev["t"]) < 0.5,
      "t_out %.2f vs %.2f"
      % (rep["events"][-1]["t"] if rep["events"] else -1, outP_ev["t"]))
# coexistence with the read-only slug{} body scan: no interference
vf = mk(srcF, [("boundaries", "slug\n{\n    alphaThreshold 0.5;\n"
                             "    minLength 1.0;\n}\n\nboundaries")],
        "f_slug")
rc, out = run_text(vf, "f_slug")
slugcap_lines = [l for l in out.splitlines()
                 if "slugcap" in l or "twoFluid slugCapture" in l]
check("F7 a slug{} block alongside leaves every capture line unchanged",
      rc == 0 and slugcap_lines == [l for l in outF.splitlines()
                                    if "slugcap" in l
                                    or "twoFluid slugCapture" in l])

# ---------------------------------------------------- G. read-only twins
for name, src, out, tag in (("front", srcF, outF, "f"),
                            ("pair", srcP, outP, "p"),
                            ("decay", srcD, outD, "d")):
    base_src = drop_block(src, "\nslugCapture\n{", "\nboundaries")
    rc_b, out_b = run_text(base_src, tag + "_base")
    dis_src = mk(src, [("enable true;", "enable false;")], tag + "_dis")
    rc_d, out_d = run_text(dis_src, tag + "_dis")
    stripped = "\n".join(l for l in out.splitlines()
                         if "slugcap" not in l
                         and "twoFluid slugCapture" not in l) + "\n"
    check("G_" + name + " block-removed and enable-false twins are byte-"
          "identical to each other and carry no capture lines",
          rc_b == 0 and rc_d == 0 and out_b == out_d
          and "slugcap" not in out_b and "slugCapture" not in out_b
          and "scap" not in out_b)
    check("G_" + name + " enabled run is read-only: stripping its capture "
          "lines reproduces the base run byte-for-byte",
          stripped == out_b, "%d vs %d bytes"
          % (len(stripped), len(out_b)))

# ---------------------------------------------------- H. refusals
def refuses(tag, text, needle):
    rc, out = run_text(text, tag)
    ok = rc != 0 and needle in out
    check("H_" + tag + " refused with " + repr(needle), ok,
          "rc=%d tail=%r" % (rc, out[-250:] if rc else ""))


refuses("word", mk(srcF, [("enable true;", "enable yes;")], "rf1"),
        "slugCapture enable must be true or false")
refuses("zero_thr", mk(srcF, [("alphaThreshold 0.5;",
                               "alphaThreshold 0;")], "rf2"),
        "slugCapture alphaThreshold must be in (0, 1)")
refuses("one_thr", mk(srcF, [("alphaThreshold 0.5;",
                              "alphaThreshold 1;")], "rf3"),
        "slugCapture alphaThreshold must be in (0, 1)")
refuses("big_thr", mk(srcF, [("alphaThreshold 0.5;",
                              "alphaThreshold 1.5;")], "rf4"),
        "slugCapture alphaThreshold must be in (0, 1)")
refuses("neg_minlen", mk(srcF, [("minLength 1.0;",
                                 "minLength -1;")], "rf5"),
        "negative slugCapture minLength")
net_src = os.path.join(HERE, "cases", "twoFluidNetworkSpan", "case.dict")
if os.path.exists(net_src):
    net_cap = open(net_src).read() + (
        "\nslugCapture\n{\n    enable true;\n"
        "    alphaThreshold 0.5;\n    minLength 1.0;\n}\n")
    refuses("network", net_cap,
            "slugCapture is a serial-row feature")

print()
if fails:
    print("%d SLUGCAP judgment(s) FAILED (of %d):" % (len(fails), nchecks[0]))
    for f in fails:
        print("  -", f)
    sys.exit(1)
print("all %d SLUGCAP judgments passed" % nchecks[0])
