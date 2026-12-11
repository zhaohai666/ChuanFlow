#!/usr/bin/env python3
"""5.455 (J7): mechanistic terrain-slug migration velocity + front/rear liquid
exchange for the distributed two-fluid kernel (chflow-1d-twofluid).

usage: check_terrain_slug_mechanistic.py <exe> <case.dict>

The gap this closes: 5.92 gave the captured terrain lump a DECLARED constant
travel velocity (self-described as a kinematic reduction) and the 5.142
dynamicUs arm needs a sealed gas pocket to eject it, which the repaired
F + G = vM identity says never forms. Neither law said anything about the slug
CHANGING VOLUME while it travels. Here the lump gets the slug-body velocity of
Per (1997) / Torres et al. (TNS-v2),

    u_s = C0 u_M + u_j,
    u_j = driftCo sqrt(g (rhoL - rhoG) D / rhoL) sin(theta) xv,
    xv  = 1 - 0.0042 (min(mu_L, mu_c)/mu_w - 1)   for mu_L > mu_w,
    mu_c = 5.86e-4 (sigma/sigma_w)^-1.034,

plus an exchange budget with the film it travels through: the front sweeps
max(0, u_s - u_L) alpha_front per unit time (never more than that cell holds),
the rear sheds depositRate times its own inventory per unit time.

Every judgment re-derives rather than echoes:

  A inertness: `migrate kinematic; exchange false;` is byte-for-byte the same
    stdout as declaring nothing, and that twin still crawls at 0.5 m/s.
  B the law closes against the DECK: us = c0uM + uj, c0uM = driftC0 times the
    rear cell's own (vsl + vsg), uj = scale sin(theta_front) xv with
    scale = driftCo sqrt(g (rhoL - rhoG) D / rhoL) rebuilt from the pipes block,
    xv = the Williams retardation of the deck's muL.
  C the kinematics close frame by frame: front - cfront = us dt, and the next
    frame's cfront is this frame's front.
  D the two optional levers move uj by exactly the factor their literature
    statement says: sigma clamps xv to 1, driftAngle full divides out sin(theta).
  E the exchange closes frame by frame (pick, dep, dV = pick - dep, and the
    reported af is the cell's alpha before the sweep put the liquid back).
  F sum(alpha dx) + sum(lump volume) is invariant with exchange live, alpha
    stays in [0, 1], psum/dsum are the running sums.
  G the advective leg is not decoration: it is identically zero in the sealed
    case, and live under an injected mixture velocity.
  H seven refusals are loud.
"""

import math
import os
import subprocess
import sys
import tempfile

if len(sys.argv) != 3:
    raise SystemExit(__doc__)
EXE, CASE = sys.argv[1:3]

fails = []
judgments = [0]


def check_true(name, cond, detail=""):
    judgments[0] += 1
    print(f"{'ok:  ' if cond else 'FAIL:'} {name}"
          + ((f" - {detail}") if detail else ""))
    if not cond:
        fails.append(name)


def check_close(name, got, want, rtol, atol=0.0):
    judgments[0] += 1
    ok = abs(got - want) <= atol + rtol * abs(want)
    print(f"{'ok:  ' if ok else 'FAIL:'} {name}: got {got!r} want {want!r}")
    if not ok:
        fails.append(name)


def expect_fatal(name, path, want=()):
    judgments[0] += 1
    r = subprocess.run([EXE, path], capture_output=True, text=True)
    msg = (r.stdout + r.stderr).lower()
    bad = r.returncode == 0 or ("fatal" not in msg and "error" not in msg)
    for w in want:
        if w.lower() not in msg:
            bad = True
    print(f"{'ok:  ' if not bad else 'FAIL:'} {name} refused "
          f"(rc={r.returncode}, want {list(want)})")
    if bad:
        fails.append(name)


# ---------------------------------------------------------------- deck facts
# pipes: 30 m @ -10, 5 @ -60, 5 @ +60, 10 @ +5, one metre per section
PIPES = [(30, -10.0), (5, -60.0), (5, 60.0), (10, 5.0)]
DX = 1.0
N = sum(n for n, _ in PIPES)
TOTAL = float(N)
SIN = [0.0] * N
_acc = 0
for _n, _a in PIPES:
    for _i in range(_n):
        SIN[_acc + _i] = math.sin(math.radians(_a))
    _acc += _n
RHO_L, RHO_G, MU_L = 1000.0, 20.0, 0.01
MU_W, SIG_W, GRAV = 1.0e-3, 7.5e-3, 9.80665
D_BORE = 0.05
C0, CO = 1.2, 0.35
KDEP = 0.02
FILM = 0.1
DT = 0.01
US_GATE = 0.5
SCALE = CO * math.sqrt(GRAV * (RHO_L - RHO_G) * D_BORE / RHO_L)
XV_BASE = 1.0 - 0.0042 * (MU_L / MU_W - 1.0)
MU_C_05 = 5.86e-4 * (0.05 / SIG_W) ** (-1.034)


def cell_of(pos):
    return min(max(int(pos / DX), 0), N - 1)


def rear_cell(s, after_pickup=False):
    # the kernel samples the pocket at (front - volume) BEFORE it exchanges, so
    # the volume it used is the reported one put back to that instant:
    #   V_at_law   = vol + dep - pick    (the velocity block runs first)
    #   V_at_shed  = vol + dep           (the deposit block runs after the sweep)
    v = s["vol"] + s.get("dep", 0.0) - (0.0 if after_pickup else s.get("pick", 0.0))
    return cell_of(max(0.0, s["cfront"] - v))


def run(path):
    r = subprocess.run([EXE, path], capture_output=True, text=True)
    if r.returncode != 0:
        raise SystemExit(f"case {path} failed rc={r.returncode}\n"
                         f"{r.stdout[-4000:]}\n{r.stderr[-2000:]}")
    return r.stdout


def parse(out):
    frames = []
    for line in out.splitlines():
        tok = line.replace("[chflow]", "").split()
        if not tok:
            continue
        if tok[0] == "t" and len(tok) >= 6:
            frames.append({"t": float(tok[1]), "cells": [], "slugs": []})
        elif tok[0] == "cell" and frames:
            c, key = {}, None
            for w in tok[2:]:
                if key is None:
                    key = w
                else:
                    try:
                        c[key] = float(w)
                    except ValueError:
                        c[key] = w
                    key = None
            frames[-1]["cells"].append(c)
        elif tok[0] == "terrain" and tok[1] == "slug" and frames:
            s = {"front": float(tok[tok.index("front") + 1]),
                 "vol": float(tok[tok.index("vol") + 1]),
                 "active": "ACTIVE" in tok,
                 "toks": tok}
            for k in ("us", "c0uM", "uj", "xv", "cfront", "pick", "dep",
                      "af", "uf", "psum", "dsum"):
                if k in tok:
                    s[k] = float(tok[tok.index(k) + 1])
            frames[-1]["slugs"].append(s)
        elif tok[0] == "terrain" and tok[1] == "deposits" and frames:
            frames[-1]["deposits"] = int(tok[2])
    return frames


def slug_frames(frames, need="us"):
    return [f for f in frames if f["slugs"] and f["slugs"][0]["active"]
            and need in f["slugs"][0]]


def liquid_total(fr):
    return (sum(c["alpha"] * DX for c in fr["cells"])
            + sum(s["vol"] for s in fr["slugs"] if s["active"]))


text = open(CASE).read()
tmp = tempfile.mkdtemp(prefix="tsm_")


def variant(name, subs):
    t = text
    for a, b in subs:
        if a not in t:
            raise SystemExit(f"variant {name}: anchor {a!r} not in the deck")
        t = t.replace(a, b)
    p = os.path.join(tmp, name + ".dict")
    open(p, "w").write(t)
    return p


# =============================== A. the increment is inert unless declared
LEGACY_KEYS = [("    migrate mechanistic;\n", ""),
               ("    driftC0 1.2;\n", ""),
               ("    driftCo 0.35;\n", ""),
               ("    exchange true;\n", ""),
               ("    depositRate 0.02;\n", "")]
out_legacy = run(variant("legacy", LEGACY_KEYS))
out_kin = run(variant("kinematic", [
    ("migrate mechanistic;", "migrate kinematic;"),
    ("exchange true;", "exchange false;")]))
check_true("A1 `migrate kinematic; exchange false;` is byte-for-byte the "
           "undeclared run", out_legacy == out_kin, f"{len(out_legacy)} chars")
fr_leg = parse(out_legacy)
leg = slug_frames(fr_leg, "front")
check_true("A2 the inert run emits no velocity-law or exchange columns",
           all("us" not in s["toks"] and "pick" not in s["toks"]
               for f in fr_leg for s in f["slugs"]),
           f"{sum(len(f['slugs']) for f in fr_leg)} slug rows")
_legpos = [f["slugs"][0]["front"] for f in leg]
check_true("A3 the undeclared twin crawls at exactly the declared 0.5 m/s "
           "(a zero increment is legal only once the front is pinned at the "
           "outlet)",
           len(_legpos) > 100
           and all(abs(b - a - US_GATE * DT) < 1e-9 or b >= TOTAL - 1e-9
                   or b < a  # the slot was re-armed by the next capture
                   for a, b in zip(_legpos, _legpos[1:])),
           f"frame increment {US_GATE * DT:.6f} m, pin at {TOTAL}")
check_true("A4 the undeclared twin's lump volume is frozen (5.92 behaviour)",
           len(set(round(f["slugs"][0]["vol"], 12) for f in leg)) == 1,
           f"V {leg[0]['slugs'][0]['vol']:.6f} m constant")

# =============================== B. the mechanistic law re-derived from the deck
fr_base = parse(run(CASE))
# the capture frame leaves calcFront at 0 (the 5.142 reporting contract: the
# velocity branch has not run this step yet), so it carries the gate value,
# not the law - it is excluded from every velocity-law judgment
act = [f for f in slug_frames(fr_base) if f["slugs"][0]["cfront"] > 0.0]
check_true("B1 the mechanistic run reports the law on every frame it ran on",
           len(act) > 1000, f"{len(act)} frames")
bad = {"sum": 0, "c0": 0, "uj": 0, "xv": 0}
for f in act:
    s = f["slugs"][0]
    if abs(s["us"] - (s["c0uM"] + s["uj"])) > 1e-14 * max(1.0, abs(s["us"])):
        bad["sum"] += 1
    ri = rear_cell(s)
    vm = f["cells"][ri]["vsl"] + f["cells"][ri]["vsg"]
    if abs(s["c0uM"] - C0 * vm) > 1e-9 * max(1e-12, abs(C0 * vm)) + 1e-13:
        bad["c0"] += 1
    fi = cell_of(s["cfront"])
    if abs(s["uj"] - SCALE * SIN[fi] * s["xv"]) > 1e-11 * SCALE:
        bad["uj"] += 1
    if abs(s["xv"] - XV_BASE) > 1e-12:
        bad["xv"] += 1
check_true("B2 us = c0uM + uj exactly, every frame", bad["sum"] == 0,
           f"{bad['sum']} offenders")
check_true("B3 c0uM = driftC0 (vsl + vsg) of the REAR cell (the model's own "
           "mixture velocity)", bad["c0"] == 0, f"{bad['c0']} offenders")
check_true("B4 uj = 0.35 sqrt(g (rhoL - rhoG) D / rhoL) sin(theta_front) xv "
           f"with scale = {SCALE:.9f} m/s rebuilt from the deck", bad["uj"] == 0,
           f"{bad['uj']} offenders")
check_true("B5 xv = 1 - 0.0042 (muL/muW - 1) for the deck's muL = 0.01 Pa s "
           "(no sigma declared, so no viscosity clamp)", bad["xv"] == 0,
           f"{bad['xv']} offenders, want {XV_BASE:.8f}")
check_true("B6 a sealed line carries no mixture velocity, so this case's "
           "migration is pure buoyancy drift",
           all(abs(f["slugs"][0]["c0uM"]) < 1e-9 for f in act),
           "c0uM == 0 throughout")
check_true("B7 the mechanistic front outruns nothing silly: 0 < us < 0.5 "
           "(the declared gate is not the velocity any more)",
           all(1e-3 < f["slugs"][0]["us"] < US_GATE for f in act),
           f"us range {min(f['slugs'][0]['us'] for f in act):.4f}.."
           f"{max(f['slugs'][0]['us'] for f in act):.4f}")

# =============================== C. the travel kinematics close frame by frame
bad_travel = bad_chain = 0
prev_front = None
for f in act:
    s = f["slugs"][0]
    if abs((s["front"] - s["cfront"]) - s["us"] * DT) > 1e-9:
        bad_travel += 1
    if prev_front is not None and abs(s["cfront"] - prev_front) > 1e-9:
        bad_chain += 1
    prev_front = s["front"]
check_true("C1 front - cfront = us dt on every frame (reportEvery 1 makes the "
           "reported velocity the one that moved the lump). The floor is 1e-9 "
           "because the front column prints 12 digits while cfront prints 17.",
           bad_travel == 0,
           f"{bad_travel} offenders")
check_true("C2 this frame's cfront is the previous frame's front",
           bad_chain == 0, f"{bad_chain} offenders")
disp = act[-1]["slugs"][0]["front"] - act[0]["slugs"][0]["front"]
check_true("C3 the lump migrates off the dip", 2.0 < disp < 25.0,
           f"{disp:.3f} m over {act[-1]['t'] - act[0]['t']:.1f} s")
base_leg = [f["slugs"][0]["front"] for f in leg]
check_true("C4 the mechanistic path differs from the declared-constant twin "
           "(differential witness that the law is live)",
           abs(disp - (base_leg[-1] - base_leg[0])) > 1.0,
           f"mechanistic {disp:.3f} m vs kinematic "
           f"{base_leg[-1] - base_leg[0]:.3f} m")

# =============================== D. the two optional levers
fr_sig = parse(run(variant("sigma", [
    ("    exchange true;", "    sigma 0.05;\n    exchange true;")])))
sig = [f for f in slug_frames(fr_sig) if f["slugs"][0]["cfront"] > 0.0]
check_true("D1 declaring sigma clamps mu_L to mu_c = 5.86e-4 (0.05/0.0075)^-1.034 "
           f"= {MU_C_05:.3e} Pa s < mu_w, which switches the Williams retardation "
           "off (xv -> 1)",
           sig and all(abs(f["slugs"][0]["xv"] - 1.0) < 1e-12 for f in sig),
           f"xv 0.9622 -> 1")
check_true("D2 uj/sin(theta) is then exactly the unretarded scale",
           all(abs(f["slugs"][0]["uj"] / SIN[cell_of(f["slugs"][0]["cfront"])]
                   - SCALE) < 1e-11 * SCALE
               for f in sig if abs(SIN[cell_of(f["slugs"][0]["cfront"])]) > 1e-6),
           f"scale {SCALE:.9f}")
fr_full = parse(run(variant("full", [
    ("    exchange true;", "    driftAngle full;\n    exchange true;")]))
)
full = [f for f in slug_frames(fr_full) if f["slugs"][0]["cfront"] > 0.0]
check_true("D3 driftAngle full removes the inclination projection "
           "(uj = scale xv, every frame)",
           full and all(abs(f["slugs"][0]["uj"] - SCALE * f["slugs"][0]["xv"])
                        < 1e-11 * SCALE for f in full),
           f"{len(full)} frames")
_r = (full[0]["slugs"][0]["uj"] / act[0]["slugs"][0]["uj"]
      if act[0]["slugs"][0]["uj"] else float("nan"))
check_close("D4 the same cell's uj is 1/sin(theta) larger under driftAngle full",
            _r, 1.0 / SIN[cell_of(act[0]["slugs"][0]["cfront"])], 1e-9)

# =============================== E. the exchange budget closes
bad_pick = bad_dep = bad_book = bad_af = bad_sign = 0
seen_pick = seen_dep = 0.0
for i in range(1, len(act)):
    s, p = act[i]["slugs"][0], act[i - 1]["slugs"][0]
    fi = cell_of(s["cfront"])
    # the shed leg samples the rear at (front - volume) AFTER the sweep grew
    # the lump, i.e. at cfront - (vol + dep)
    ri = cell_of(max(0.0, s["cfront"] - (s["vol"] + s["dep"])))
    a_f = act[i]["cells"][fi]["alpha"]
    a_r = act[i]["cells"][ri]["alpha"]
    a_pre_f = a_f + s["pick"] / DX - (s["dep"] / DX if ri == fi else 0.0)
    a_pre_r = a_r - s["dep"] / DX + (s["pick"] / DX if ri == fi else 0.0)
    want = min(max(0.0, (s["us"] - s["uf"]) * s["af"]) * DT,
               max(0.0, s["af"] - FILM) * DX)
    if abs(s["pick"] - want) > 1e-14 + 1e-9 * want:
        bad_pick += 1
    # the shed leg sees the volume the sweep just grew, so the rate law
    # resolves to the closed form dep = k V_final dt / (1 - k dt)
    want_d = min(KDEP * s["vol"] * DT / (1.0 - KDEP * DT),
                 max(0.0, 1.0 - a_pre_r) * DX)
    if abs(s["dep"] - want_d) > 1e-13 + 1e-9 * want_d:
        bad_dep += 1
    if abs((s["vol"] - p["vol"]) - (s["pick"] - s["dep"])) > 1e-9:
        bad_book += 1
    if abs(s["af"] - a_pre_f) > 1e-11:
        bad_af += 1
    if (s["us"] - s["uf"]) <= 0.0 and s["pick"] > 0.0:
        bad_sign += 1
    seen_pick += s["pick"]
    seen_dep += s["dep"]
check_true("E1 pick = max(0,(us - uL_front) alpha_front) dt, capped at what "
           "that cell holds", bad_pick == 0,
           f"{bad_pick} offenders, {seen_pick:.4f} m swept in total")
check_true("E2 dep = min(depositRate V dt, V, the rear cell's remaining room)",
           bad_dep == 0, f"{bad_dep} offenders, {seen_dep:.4f} m shed in total")
check_true("E3 dV = pick - dep on every frame (1e-9: the volume column prints "
           "12 digits, the legs print 17)", bad_book == 0, f"{bad_book} offenders")
_cum = ((act[-1]["slugs"][0]["vol"] - act[0]["slugs"][0]["vol"])
        - ((act[-1]["slugs"][0]["psum"] - act[0]["slugs"][0]["psum"])
           - (act[-1]["slugs"][0]["dsum"] - act[0]["slugs"][0]["dsum"])))
check_close("E3b the cumulative form closes against the 17-digit running sums",
            _cum, 0.0, 0.0, atol=1e-10)
check_true("E4 the reported af is the front cell's alpha with the swept liquid "
           "put back (the loop closes against the cell rows)", bad_af == 0,
           f"{bad_af} offenders")
check_true("E5 the sweep never runs backwards: pick > 0 only where us > uL",
           bad_sign == 0, f"{bad_sign} offenders")
check_true("E6 both legs are live - the 5.92 lump cannot do this at all",
           seen_pick > 1e-4 and seen_dep > 1e-4,
           f"pick {seen_pick:.4f} m, dep {seen_dep:.4f} m")
check_true("E7 the lump changes size in flight",
           abs(act[-1]["slugs"][0]["vol"] - act[1]["slugs"][0]["vol"]) > 1e-4,
           f"V {act[1]['slugs'][0]['vol']:.4f} -> "
           f"{act[-1]['slugs'][0]['vol']:.4f} m")
fr_ek = parse(run(variant("exchkin", [
    ("migrate mechanistic;", "migrate kinematic;")])))
ek = slug_frames(fr_ek, "pick")
_ekpos = [f["slugs"][0]["front"] for f in ek]
check_true("E8 exchange is independent of the velocity law: the kinematic twin "
           "with exchange live still crawls at exactly the declared 0.5 m/s "
           "(and reports no cfront - that column belongs to the two laws)",
           len(_ekpos) > 1000 and all(
               "cfront" not in f["slugs"][0] for f in ek)
           and all(abs(b - a - US_GATE * DT) < 1e-9 or b >= TOTAL - 1e-9 or b < a
                   for a, b in zip(_ekpos, _ekpos[1:])),
           f"{len(_ekpos)} frames")
check_true("E9 that twin reports the exchange legs but no velocity-law columns",
           all("c0uM" not in s["toks"] and "uj" not in s["toks"]
               and "pick" in s["toks"] for f in ek for s in f["slugs"]),
           "column gating")

# =============================== F. conservation
L0 = liquid_total(fr_base[0])
Lmax = max(abs(liquid_total(f) - L0) for f in fr_base)
check_true("F1 sum(alpha dx) + sum(lump volume) is an exact invariant with "
           "exchange live", Lmax <= 1e-9 * L0,
           f"L0 {L0:.6f} m, max drift {Lmax:.3e}")
check_true("F2 alpha stays in [0, 1] on every cell and frame",
           all(-1e-12 <= c["alpha"] <= 1.0 + 1e-12 for f in fr_base
               for c in f["cells"]), "holdup bounds")
check_true("F3 the lump inventory never goes negative",
           all(s["vol"] >= -1e-15 for f in fr_base for s in f["slugs"]),
           "inventory bound")
# the leg loop starts at the second law frame, so add the first one back
_pick_all = seen_pick + act[0]["slugs"][0]["pick"]
_dep_all = seen_dep + act[0]["slugs"][0]["dep"]
check_true("F4 psum/dsum are the running sums of the per-frame legs",
           abs(act[-1]["slugs"][0]["psum"] - _pick_all) < 1e-9
           and abs(act[-1]["slugs"][0]["dsum"] - _dep_all) < 1e-9,
           f"psum {act[-1]['slugs'][0]['psum']:.6f} m, "
           f"dsum {act[-1]['slugs'][0]['dsum']:.6f} m")

check_true("F5 the sweep respects the declared residual film (the drawn cell "
           "never goes below filmFloor)",
           all(f["cells"][cell_of(f["slugs"][0]["cfront"])]["alpha"]
               >= FILM - 1e-12 for f in act if f["slugs"][0]["pick"] > 0.0),
           f"filmFloor {FILM}")

# =============================== G. the advective leg is not decoration
fr_flow = parse(run(variant("flow", [
    ("    inlet  { type sealed; }",
     "    inlet  { type phaseRates; vsl 0.0; vsg 0.02; }"),
    ("endTime 60;", "endTime 20;")])))
fl = [f for f in slug_frames(fr_flow) if f["t"] > 5.0]
check_true("G1 under an injected mixture velocity the C0 leg is live",
           len(fl) > 100 and all(abs(f["slugs"][0]["c0uM"]) > 1e-4 for f in fl),
           f"min |c0uM| {min(abs(f['slugs'][0]['c0uM']) for f in fl):.4f} m/s"
           if fl else "no frames")
bad_cf = 0
for f in fl:
    s = f["slugs"][0]
    ri = rear_cell(s)
    vm = f["cells"][ri]["vsl"] + f["cells"][ri]["vsg"]
    if abs(s["c0uM"] - C0 * vm) > 1e-9 * max(1e-12, abs(C0 * vm)) + 1e-13:
        bad_cf += 1
check_true("G2 the same rear-cell C0 u_M identity holds under injection",
           bad_cf == 0, f"{bad_cf} offenders")
# both decks ran 20 s of law; compare like with like over that window
_d_flow = fl[-1]["slugs"][0]["front"] - fl[0]["slugs"][0]["front"]
_base20 = [f for f in act if 5.0 <= f["t"] <= fl[-1]["t"]]
_d_base = _base20[-1]["slugs"][0]["front"] - _base20[0]["slugs"][0]["front"]
_tspan = fl[-1]["t"] - _base20[0]["t"]
check_true("G3 injection makes the lump outrun the drift-only case over the "
           "same window (the advective leg adds 1.2 x 0.02 = 0.024 m/s)",
           _d_flow > _d_base + 0.5 * C0 * 0.02 * _tspan,
           f"{_d_flow:.3f} m vs {_d_base:.3f} m over {_tspan:.1f} s")

# =============================== H. refusals
expect_fatal("H1 migrate mechanistic declared together with dynamicUs",
             variant("r1", [("    exchange true;",
                             "    dynamicUs true;\n    gasCapTime 30;\n"
                             "    exchange true;")]),
             ("two velocity laws",))
expect_fatal("H2 mechanistic without the slugVelocity cycle gate",
             variant("r2", [("slugVelocity 0.5;", "slugVelocity 0;")]),
             ("cycle switch",))
expect_fatal("H3 unknown migrate word",
             variant("r3", [("migrate mechanistic;", "migrate driftflux;")]),
             ("driftflux",))
expect_fatal("H4 unknown driftAngle word",
             variant("r4", [("    exchange true;",
                             "    driftAngle sloped;\n    exchange true;")]),
             ("sloped",))
expect_fatal("H5 exchange declared without a deposition rate",
             variant("r5", [("    depositRate 0.02;\n", "")]),
             ("depositRate",))
expect_fatal("H6 non-positive driftC0",
             variant("r6", [("driftC0 1.2;", "driftC0 0;")]))
expect_fatal("H7 negative sigma",
             variant("r7", [("    exchange true;",
                             "    sigma -1;\n    exchange true;")]))

print()
if fails:
    print(f"FAILED {len(fails)}/{judgments[0]}: " + ", ".join(fails))
    raise SystemExit(1)
print(f"ALL {judgments[0]} JUDGMENTS GREEN")
