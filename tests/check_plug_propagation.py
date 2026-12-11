#!/usr/bin/env python3
# 5.456 (J8): hydrate plug PROPAGATION.
#
# The 5.411 lifecycle ended at "the plug is stuck in the cell that made it". This
# checker runs the propagation arm and closes, frame by frame, every ledger entry the
# new step makes. Nothing here echoes the kernel: each judgment re-derives a reported
# column from other reported columns.
#
#   * DETACHMENT: the cell that releases reports a zero occlusion on that frame (the
#     release empties it and nothing in the same step writes behind it), and it can
#     only release if it stood within one cohesion increment of the depth - the bound
#     the declared growth law puts on what one step can add.
#   * BALANCE: dp_mob = 4 criticalShear V / D from the piston's own printed length,
#     dp from the printed pressure profile over the cells the kernel reads (the rear
#     cell to the cell just ahead of the front), and the MOBILE/STALLED verdict from
#     those two.
#   * KINEMATICS: a moving piston is extruded AT the mixture velocity of the cell
#     holding its front face - a full-bore piston leaves the flow model no other
#     conduit - so u == vsl + vsg there; a stalled one reports u = 0. The front then
#     advances by exactly u*dt and never past the exit.
#   * LEDGER: the piston's length changes by exactly what it scavenged minus what it
#     dissolved, and the running sums agree with the per-step increments.
#   * SCAVENGE: the gather pass takes gatherRate*dt of whatever occlusion the front
#     cell holds at that moment, pistons one after another, so N pistons sharing a
#     cell leave it holding phi * (1 - R)^N. Since the cell reports that final value,
#         sum(gather of the pistons fronting in cell i)
#             == dx * phi_i * ((1 - R)^-N - 1)
#     is an identity over printed columns: the cohesion growth of the same iteration
#     is an unknown input to both sides and cancels. A cell that released this step was
#     emptied before the gather pass, so every gather out of it must be nil. The
#     dissolved material re-enters the slurry hydrate of the tail cell, a field the
#     flow advects too, so that leg is priced on the piston side.
#   * HEADLINE: `plug travel` counts released pistons, `moving` sums their advance;
#     both are re-derived from the per-frame lines.
#
# Plus the two degenerate legs (gatherRate 0 / dissolveRate 0), the release depth that
# gates the whole arm, a piston strength that holds them down, and six refusals.
import os
import re
import subprocess
import sys

EXE = sys.argv[1]
CASE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "cases",
                    "plugPropagation", "case.dict")

DT = 4.0e-3
NX = 50
DX = 2.0
TOTAL = 100.0
BORE = 0.05
CRIT = 20.0
DETACH = 0.15
GATHER = 0.5
DISSOLVE = 0.02
COH = 40.0
MAXF = 0.8
RATE = GATHER * DT                    # share of the front cell one piston takes/step
STEP_GROWTH = COH * 0.5 * 0.9 * DT    # most occlusion one cohesion step can add here
SECTIONS = 1501
# the pressure and velocity columns go through the 12-digit num(), so a re-derivation
# that reads them off the report cannot claim better than ~1e-3 Pa at 7 MPa
PTOL = 1e-3

fails = []
judgments = [0]


def check_true(cond, msg):
    judgments[0] += 1
    if not cond:
        fails.append(msg)
        print("FAIL " + msg)


def check_close(got, want, tol, what):
    judgments[0] += 1
    if not (got == got and abs(got - want) <= tol):
        fails.append("%s: got %.10g want %.10g (tol %.1g)" % (what, got, want, tol))
        print("FAIL " + fails[-1])


def cell_at(arc):
    i = int(arc / DX)
    return max(0, min(NX - 1, i))


def parse(out):
    frames = []
    cur = None
    for line in out.splitlines():
        if line.startswith("[chflow] t ") and " vm " in line:
            cur = {"t": float(line.split()[2]), "cells": [], "lumps": [],
                   "max": None, "budget": None, "failing": None, "travel": None}
            frames.append(cur)
            continue
        if cur is None:
            continue
        if line.startswith("[chflow] cell "):
            it = line.split()
            d = {"i": int(it[2])}
            k = None
            for tk in it[3:]:
                if k is None:
                    k = tk
                    continue
                d[k] = float(tk)
                k = None
            cur["cells"].append(d)
        elif line.startswith("[chflow] plug lump "):
            it = line.split()
            d = {"slot": int(it[3]), "t": cur["t"]}
            i = 4
            while i < len(it):
                if it[i] in ("MOBILE", "STALLED"):
                    d["state"] = it[i]
                    i += 1
                elif it[i] == "from":
                    d["from"] = int(it[i + 1])
                    i += 2
                else:
                    d[it[i]] = float(it[i + 1])
                    i += 2
            cur["lumps"].append(d)
        elif line.startswith("[chflow] plug max "):
            it = line.split()
            cur["max"] = float(it[3])
            cur["budget"] = float(it[9])
            cur["failing"] = int(it[11])
        elif line.startswith("[chflow] plug travel "):
            it = line.split()
            cur["travel"] = (float(it[3]), float(it[5]))
    return frames


def run(text):
    path = os.path.join(os.environ.get("TEST_TMPDIR", "/tmp"), "plug_prop_case.dict")
    with open(path, "w") as fh:
        fh.write(text)
    proc = subprocess.run([EXE, path], capture_output=True, text=True, timeout=900)
    return proc.returncode, proc.stdout, proc.stderr


def expect_fatal(tag, text, needle):
    rc, out, err = run(text)
    blob = out + err
    check_true(rc != 0, "rejection " + tag + ": expected a refusal, rc=" + str(rc))
    check_true(needle in blob, "rejection " + tag + ": text " + repr(needle) + " not in "
               + (blob.splitlines()[-1][:200] if blob.strip() else "nothing"))


CASE_TEXT = open(CASE).read()
rc, out, err = run(CASE_TEXT)
if rc != 0:
    print(out)
    print(err, file=sys.stderr)
    sys.exit("deck rc=" + str(rc))
fr = parse(out)
check_true(len(fr) == SECTIONS, "frame count %d != %d" % (len(fr), SECTIONS))

# ------------------------------------------------------------- the arm is opt-in
undeclared = CASE_TEXT
for drop in ("propagate true;", "detachFraction 0.15;", "gatherRate 0.5;",
             "dissolveRate 0.02;"):
    undeclared = re.sub(r"^ *" + re.escape(drop) + r".*\n", "", undeclared, flags=re.M)
code_only = "\n".join(l for l in undeclared.splitlines() if not l.strip().startswith("//"))
check_true(not any(w in code_only for w in
                   ("detachFraction", "gatherRate", "dissolveRate", "propagate")),
           "twin deck still names the arm")
rc, out_u, _ = run(undeclared)
check_true(rc == 0, "undeclared twin rc=" + str(rc))
check_true("[chflow] plug travel" not in out_u, "undeclared twin reports a travel ledger")
check_true(" phi " not in out_u, "undeclared twin prints the phi column")
check_true("plug lump" not in out_u, "undeclared twin releases pistons")
check_true(" phi " in out, "declared arm lost the phi column")
check_true(max(c["phi"] for f in fr for c in f["cells"]) > 0.0,
           "phi column is flat zero - the occlusion never grew")
check_true(min(c["alpha"] for f in fr for c in f["cells"]) > 1e-12,
           "a section ran dry, which would move the dissolve leg out of the slurry and "
           "onto the bore occlusion")

cells_of = {f["t"]: {c["i"]: c for c in f["cells"]} for f in fr}

# ----------------------------------------------------- the frame-by-frame ledger
births = 0
mobile = stalled = parked = 0
advance_sum = 0.0
max_front = 0.0
judged_g = 0
bad_zero = bad_deep = bad_vol = bad_sum = bad_g = bad_born = 0
bad_u = bad_mob = bad_dp = bad_verdict = bad_adv = bad_run = 0
seen = {}
prev_t = None
for f in fr:
    cnt = {}           # pistons whose front cell was i at the start of the step
    took = {}          # metres they handed over to i
    born = set()       # cells emptied by a release in this step
    cur = {}
    for l in f["lumps"]:
        s = l["slot"]
        prev = seen.get(s)
        if prev is None:
            born.add(l["from"])
        else:
            fi = cell_at(prev["front"])
            ri = cell_at(max(0.0, prev["front"] - prev["vol"]))
            if fi != ri:                 # a piston inside one cell scavenges nothing
                cnt[fi] = cnt.get(fi, 0) + 1
                took[fi] = took.get(fi, 0.0) + l["g"]
        cur[s] = l

    for i, n in cnt.items():
        if i in born:
            if took[i] != 0.0:
                bad_born += 1            # an emptied cell has nothing to give
            continue
        want = DX * cells_of[f["t"]][i]["phi"] * ((1.0 - RATE) ** (-n) - 1.0)
        if abs(took[i] - want) > 2e-12:
            bad_g += 1
        else:
            judged_g += n

    for l in f["lumps"]:
        s = l["slot"]
        prev = seen.get(s)
        if prev is None:
            births += 1
            if cells_of[f["t"]][l["from"]]["phi"] != 0.0:
                bad_zero += 1            # the release must empty the cell
            if prev_t is not None:
                pb = cells_of[prev_t][l["from"]]
                allow = min(COH * pb["alpha"] * pb["h"] * max(0.0, 1.0 - pb["phi"]) * DT,
                            pb["alpha"] * pb["h"])
                if pb["phi"] + allow < DETACH - 1e-12:
                    bad_deep += 1        # released before one step could bring it due
            continue
        if abs((l["vol"] - prev["vol"]) - (l["g"] - l["d"])) > 2e-12:
            bad_vol += 1                 # the piston's own ledger
        if (abs(l["gsum"] - prev["gsum"] - l["g"]) > 2e-12
                or abs(l["dsum"] - prev["dsum"] - l["d"]) > 2e-12):
            bad_sum += 1
        fi = cell_at(prev["front"])
        ri = cell_at(max(0.0, prev["front"] - prev["vol"]))
        if abs(l["mob"] - 4.0 * CRIT * prev["vol"] / BORE) > 1e-9:
            bad_mob += 1                 # dp_mob = 4 tau V / D
        dp = (cells_of[prev_t][ri]["p"] - cells_of[prev_t][min(fi + 1, NX - 1)]["p"])
        if abs(l["dp"] - dp) > PTOL:
            bad_dp += 1
        if (l["state"] == "MOBILE") != (dp >= l["mob"] - PTOL):
            bad_verdict += 1
        if l["state"] == "MOBILE":
            mobile += 1
            cm = cells_of[f["t"]][cell_at(l["front"])]
            if abs(l["u"] - (cm["vsl"] + cm["vsg"])) > PTOL:
                bad_u += 1               # extruded AT the mixture velocity
        else:
            stalled += 1
            if l["u"] != 0.0:
                bad_u += 1
        parked_inlet = abs(l["front"] - l["vol"]) < 1e-12
        want_adv = max(0.0, min(l["u"] * DT, TOTAL - prev["front"]))
        adv = l["front"] - prev["front"]
        if parked_inlet:
            if adv < want_adv - 1e-9:
                bad_run += 1
        else:
            if abs(adv - want_adv) > 1e-9:
                bad_adv += 1
            advance_sum += want_adv
        if l["front"] > TOTAL + 1e-9 or adv < -1e-9:
            bad_adv += 1
        if l["front"] >= TOTAL - 1e-12:
            parked += 1
        max_front = max(max_front, l["front"])
    seen = cur
    prev_t = f["t"]

check_true(births > 20, "only %d pistons detached" % births)
check_true(bad_zero == 0, "%d releases left the source cell occluded" % bad_zero)
check_true(bad_deep == 0, "%d releases came from cells a cohesion step short of the "
           "release depth" % bad_deep)
check_true(bad_born == 0, "%d pistons scavenged a cell that released this step" % bad_born)
check_true(judged_g > 1000, "only %d piston gathers were bookable against a cell" % judged_g)
check_true(bad_g == 0, "%d cells did not hand over exactly what their pistons took" % bad_g)
check_true(bad_vol == 0, "%d frames broke V_new = V_old + gather - dissolve" % bad_vol)
check_true(bad_sum == 0, "%d frames broke the running gather/dissolve sums" % bad_sum)
check_true(bad_mob == 0, "%d frames broke dp_mob = 4 criticalShear V / D" % bad_mob)
check_true(bad_dp == 0, "%d frames did not read dp off the reported profile" % bad_dp)
check_true(bad_verdict == 0, "%d verdicts disagree with dp vs dp_mob" % bad_verdict)
check_true(bad_u == 0, "%d speeds are neither the mixture velocity nor zero" % bad_u)
check_true(bad_adv == 0, "%d advances are not u*dt (or ran past the exit)" % bad_adv)
check_true(bad_run == 0, "%d inlet-parked pistons retreated" % bad_run)
check_true(mobile > 100, "only %d moving frames - the extrusion is not witnessed" % mobile)
check_true(stalled > 1000, "only %d stalled frames - the balance is not witnessed" % stalled)
check_true(parked > 0 and max_front >= TOTAL - 1e-9,
           "no piston reached the exit (max front %.3f)" % max_front)
head = fr[-1]["travel"]
check_true(head is not None and abs(head[0] - births) < 0.5,
           "travel count %s != %d releases" % (head[0] if head else None, births))
check_close(head[1], advance_sum, 1e-6, "travel ledger vs the sum of the advances")
check_true(all(f["failing"] == 0 for f in fr),
           "the burst latch fired - strength no longer separates from mobility")
check_true(all(0.0 - 1e-12 <= c["phi"] <= MAXF + 1e-12 for f in fr for c in f["cells"]),
           "the reported occlusion left [0, maxFraction]")
check_true(all(f["max"] < DETACH + STEP_GROWTH + 1e-12 for f in fr),
           "the report shows occlusion a whole step past the release depth")

# ---------------------------------------------------------------- degenerate legs
rc, out_nog, _ = run(CASE_TEXT.replace("gatherRate 0.5;", "gatherRate 0;"))
check_true(rc == 0, "gatherRate 0 rc=" + str(rc))
g0 = parse(out_nog)
check_true(all(l["g"] == 0.0 and l["gsum"] == 0.0 for f in g0 for l in f["lumps"]),
           "gatherRate 0 still scavenges")
prev_v = {}
grew = 0
for f in g0:
    for l in f["lumps"]:
        if l["slot"] in prev_v and l["vol"] > prev_v[l["slot"]] + 1e-15:
            grew += 1
        prev_v[l["slot"]] = l["vol"]
check_true(grew == 0, "%d frames grew a piston although gatherRate is 0" % grew)
check_true(g0[-1]["travel"][0] > 20, "gatherRate 0 stopped releasing")
check_true(g0[-1]["travel"][1] > 0.0, "gatherRate 0 stopped the pistons moving")

rc, out_nod, _ = run(CASE_TEXT.replace("dissolveRate 0.02;", "dissolveRate 0;"))
check_true(rc == 0, "dissolveRate 0 rc=" + str(rc))
d0 = parse(out_nod)
check_true(all(l["d"] == 0.0 and l["dsum"] == 0.0 for f in d0 for l in f["lumps"]),
           "dissolveRate 0 still dissolves")
check_true(d0[-1]["travel"][0] > 20, "dissolveRate 0 stopped releasing")
# a piston that cannot dissolve never dies, so the live slots pile up and the line can
# then release at most one piston per cell
check_true(len(d0[-1]["lumps"]) >= d0[-1]["travel"][0] - 1.0,
           "pistons died although dissolveRate is 0")

# ------------------------------------ strength holds them down, it does not gate
rc, out_hard, _ = run(CASE_TEXT.replace("criticalShear 20;", "criticalShear 400;"))
check_true(rc == 0, "criticalShear 400 rc=" + str(rc))
h0 = parse(out_hard)
check_true(h0[-1]["travel"][0] > 20,
           "the release depth should not care about the piston strength")
check_true(h0[-1]["travel"][1] < head[1],
           "a 20x stronger piston balance moved as far (%.3f vs %.3f)"
           % (h0[-1]["travel"][1], head[1]))
check_true(all(l["state"] == "STALLED" or l["dp"] >= l["mob"] - PTOL
               for f in h0 for l in f["lumps"]),
           "a moving piston in the strong variant does not satisfy its balance")

# --------------------------------------- the release depth gates the whole arm
rc, out_deep, _ = run(CASE_TEXT.replace("detachFraction 0.15;", "detachFraction 0.6;"))
check_true(rc == 0, "detachFraction 0.6 rc=" + str(rc))
p0 = parse(out_deep)
check_true("plug lump" not in out_deep,
           "a piston detached although the depth sits above what this line's slurry can "
           "give")
check_true(p0[-1]["travel"] == (0.0, 0.0), "the travel ledger moved without a release")
check_true(max(c["phi"] for f in p0 for c in f["cells"]) > 0.3,
           "at detachFraction 0.6 the occlusion stopped growing anyway, so the variant "
           "would not show a gated release")

rc, out_zero, _ = run(CASE_TEXT.replace("detachFraction 0.15;", "detachFraction 0;"))
check_true(rc == 0, "detachFraction 0 rc=" + str(rc))
check_true("plug lump" not in out_zero,
           "detachFraction 0 defaults to the cap (maxFraction 0.8), which this line "
           "cannot reach, so nothing may release")

# ------------------------------------------------------------- rejections (6)
expect_fatal("propagate not a bool",
             CASE_TEXT.replace("propagate true;", "propagate 1;"),
             "blockage plug propagate must be true")
expect_fatal("detachFraction above the cap",
             CASE_TEXT.replace("detachFraction 0.15;", "detachFraction 0.9;"),
             "detachFraction cannot exceed maxFraction")
expect_fatal("negative gather",
             CASE_TEXT.replace("gatherRate 0.5;", "gatherRate -1;"),
             "gatherRate/dissolveRate must not be negative")
expect_fatal("negative dissolve",
             CASE_TEXT.replace("dissolveRate 0.02;", "dissolveRate -0.5;"),
             "gatherRate/dissolveRate must not be negative")
expect_fatal("unknown key",
             CASE_TEXT.replace("propagate true;", "propagates true;"),
             "blockage plug declares unknown key 'propagates'")
expect_fatal("ledger keys without the arm",
             CASE_TEXT.replace("propagate true;", "propagate false;"),
             "belong to propagate true")

print()
if fails:
    print("FAILED %d/%d: " % (len(fails), judgments[0]) + " | ".join(fails[:8]))
    raise SystemExit(1)
print(f"ALL {judgments[0]} JUDGMENTS GREEN")
