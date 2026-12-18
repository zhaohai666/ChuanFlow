#!/usr/bin/env python3
"""Verification of the opt-in three-phase independent conservation mode (5.530, THCONS).

The increment: with `waterPhase{ threePhaseConservation true; }` the transport
step stops deriving the oil holdup as the residual of one closure liquid flux
and the gas holdup as the complement of the liquid holdup. Instead three
phase-volume fluxes are built from each phase's OWN face velocity and upwinded
on its own holdup,

    alpha_f = (aL+aR)/2,  fw_f = (fwL+fwR)/2,  d_f = (dL+dR)/2,
    sW_f = (sWL+sWR)/2,
    vL_f = vM - (1-alpha_f) d_f,   vG_f = vM + alpha_f d_f,
    vW_f = vL_f + (1-fw_f) sW_f,   vO_f = vL_f - fw_f sW_f,
    F_k^raw = alpha_k^{upwind on sign(v_k_f)} v_k_f,

and the raw sum is projected onto the mixture volume flux by a common per-face
correction distributed over the face phase fractions,

    delta = vM - (F_g^raw + F_w^raw + F_o^raw),
    F_k = F_k^raw + alpha_k_face delta,     sum_k F_k = vM.

Boundary faces keep the existing phase supplies (sum = vM there too), so
sum_k alpha_k stays one and each phase obeys its own conservative divergence.
Every step reports aO/aW/aG per cell (17 digits) and Fo/Fw/Fg/vm per face
(17 digits); the checker replays everything from the report alone.

Criterion makeup:
  A. DECLARATION AND BYTES. Both decks echo `threePhaseConservation true`,
     carry the aO/aW/aG columns and the face3 rows; `false` is byte-identical
     to deleting the key; the block-free twin prints none of the new tokens.
  B. ALGEBRAIC PHASE IDENTITIES. Every cell/frame: aO+aW+aG == 1, aW == wA ==
     alpha*water, all in [0,1]. Every face/frame: Fo+Fw+Fg == vm; boundary
     faces match the imposed per-phase supplies (phaseRates inlet 0.024/0.036/
     0.24, outlet Fw == water_last*(Fo+Fw); sealed zeros) and the report vm.
  C. CONSERVATIVE REPLAY. From the printed face fluxes every phase holdup is
     re-derived cell by cell and frame by frame to roundoff, and the per-phase
     boundary budget closes. The interior face fluxes are independently
     recomputed from the published cell states (alpha/water of frame k, slip
     and water slip of frame k+1) to the flux-rule formula above.
  D. SEALED SEGREGATION. In the sealed inclined column each phase inventory is
     invariant over all frames to machine precision while the centroids move:
     gas up-dip, oil down-dip, water down-dip slower than oil in absolute
     terms (water overtakes oil: cW-cO increases) - all monotone.
  E. FLOWING FRONT. In the horizontal line the drier initial column is flooded
     by the wetter feed: the water cut rises at the inlet, decays monotonically
     along the line, and the outlet lags below the initial 0.2. The block-free
     waterPhase twin runs a different profile (upwind own-phase fluxes vs the
     mixture Godunov flux + drift), so the new mode is not an inert relabel.
  F. REFUSALS. Non-boolean words and numbers, zuber, gravitySlip, default
     stratified, and combinations with content riders / sixEquation fail loudly.

usage: check_two_fluid_three_phase.py <exe> <line-case.dict> <sealed-case.dict>
"""
import os
import re
import shutil
import subprocess
import sys
import tempfile

if len(sys.argv) != 4:
    raise SystemExit(__doc__)

EXE = os.path.abspath(sys.argv[1])
CASE_LINE = os.path.abspath(sys.argv[2])
CASE_SEALED = os.path.abspath(sys.argv[3])
TMP = tempfile.mkdtemp(prefix="cf_thcons_")

NCHECK = 0
FAILS = 0


def check(cond, msg):
    global NCHECK, FAILS
    NCHECK += 1
    if not cond:
        FAILS += 1
        print("FAIL:", msg)


def ok(msg):
    print("OK  " + msg)


def run_text(text, tag):
    path = os.path.join(TMP, tag + ".dict")
    with open(path, "w") as fh:
        fh.write(text)
    p = subprocess.run([EXE, path], capture_output=True, text=True, cwd=TMP)
    out = (p.stdout or "") + (p.stderr or "")
    return p.returncode, out


def run_file(path, tag):
    p = subprocess.run([EXE, path], capture_output=True, text=True, cwd=TMP)
    return p.returncode, (p.stdout or "") + (p.stderr or "")


def refuse(tag, text, needle):
    code, out = run_text(text, tag)
    check(code != 0, "%s was accepted, expected refusal mentioning %r" % (tag, needle))
    check(needle in out, "%s refused without %r: %s" % (tag, needle, out[-300:]))


def block_body(text, name):
    """Body of the top-level `name { ... }` block."""
    m = re.search(r"(?m)^\s*" + re.escape(name) + r"\s*\{", text)
    if not m:
        raise SystemExit("no top-level block %r in deck" % name)
    i = text.index("{", m.start())
    depth = 0
    for pos in range(i, len(text)):
        if text[pos] == "{":
            depth += 1
        elif text[pos] == "}":
            depth -= 1
            if depth == 0:
                return text[i + 1:pos]
    raise SystemExit("unbalanced block %r" % name)


def scalar(block, key, default=None):
    m = re.search(r"(?m)(?<![\w])" + re.escape(key) + r"\s+(-?[\d.]+(?:[eE][+-]?\d+)?)\s*;",
                  block)
    if not m:
        if default is not None:
            return default
        raise SystemExit("missing scalar %r in deck block" % key)
    return float(m.group(1))


def word(block, key, default=None):
    m = re.search(r"(?m)(?<![\w])" + re.escape(key) + r"\s+([A-Za-z_]\w*)\s*;", block)
    if not m:
        return default
    return m.group(1)


def parse_frames(out):
    frames = []
    cur = None
    for ln in out.splitlines():
        if not ln.startswith("[chflow] "):
            continue
        body = ln[9:]
        if body.startswith("t "):
            d = {k: float(v) for k, v in
                 re.findall(r"(\w+) (-?[\d.eE+-]+)", body)}
            cur = {"t": d["t"], "vm": d["vm"], "cells": [], "faces": []}
            frames.append(cur)
        elif body.startswith("cell "):
            if cur is None:
                continue
            m = re.match(r"cell (\d+) (.*)$", body)
            d = {k: float(v) for k, v in
                 re.findall(r"(\w+) (-?[\d.eE+-]+)", m.group(2))}
            d["_i"] = int(m.group(1))
            cur["cells"].append(d)
        elif body.startswith("face3 "):
            if cur is None:
                continue
            m = re.match(r"face3 (\d+) (.*)$", body)
            d = {k: float(v) for k, v in
                 re.findall(r"(\w+) (-?[\d.eE+-]+)", m.group(2))}
            d["_j"] = int(m.group(1))
            cur["faces"].append(d)
    return frames


def deck_info(text):
    body = block_body(text, "pipes")
    geo = block_body(text, "pipes")
    # first pipe declaration contains its own braces
    m = re.search(r"(\w+)\s*\{([^}]*)\}", body)
    if not m:
        raise SystemExit("no pipe geometry in deck")
    g = m.group(2)
    info = {}
    info["length"] = scalar(g, "length")
    info["sections"] = int(round(scalar(g, "sections")))
    info["diameter"] = scalar(g, "diameter")
    info["angleDeg"] = scalar(g, "angleDeg", 0.0)
    info["dx"] = info["length"] / info["sections"]
    info["dt"] = scalar(block_body(text, "time"), "dt")
    info["endTime"] = scalar(block_body(text, "time"), "endTime")
    init = block_body(text, "initial")
    info["alpha0"] = scalar(init, "alpha")
    info["water0"] = scalar(init, "water")
    wp = block_body(text, "waterPhase")
    info["rhoWater"] = scalar(wp, "rhoWater")
    info["wpDrag"] = scalar(wp, "interfacialDrag")
    cl = block_body(text, "closure")
    info["closure"] = word(cl, "model", "wallis")
    info["slipVelocity"] = scalar(cl, "slipVelocity", 0.0)
    info["closureDrag"] = scalar(cl, "interfacialDrag", 0.0)
    bd = block_body(text, "boundaries")
    inb = re.search(r"inlet\s*\{([^}]*)\}", bd)
    outb = re.search(r"outlet\s*\{([^}]*)\}", bd)
    info["inlet"] = inb.group(1) if inb else ""
    info["outlet"] = outb.group(1) if outb else ""
    info["inType"] = word(info["inlet"], "type", "")
    info["outType"] = word(info["outlet"], "type", "")
    info["vsl"] = scalar(info["inlet"], "vsl", 0.0)
    info["vsg"] = scalar(info["inlet"], "vsg", 0.0)
    info["wfIn"] = scalar(info["inlet"], "waterFraction", 0.0)
    return info


def cut_key(text):
    """Deck with the `threePhaseConservation true;` line removed."""
    out = re.sub(r"(?m)^\s*threePhaseConservation\s+true\s*;\s*\n", "", text)
    if out == text:
        raise SystemExit("deck has no threePhaseConservation true; line")
    return out


def false_key(text):
    out = text.replace("threePhaseConservation true;",
                       "threePhaseConservation false;")
    if out == text:
        raise SystemExit("deck has no threePhaseConservation true; line")
    return out


def replay_update(fr, dt, dx):
    """Re-derive aO/aW/aG from the previous frame and the frame's own face3."""
    worst = 0.0
    for k in range(len(fr) - 1):
        a = fr[k]["cells"]
        b = fr[k + 1]["cells"]
        faces = fr[k + 1]["faces"]
        n = len(a)
        F = {
            "aO": [f["Fo"] for f in faces],
            "aW": [f["Fw"] for f in faces],
            "aG": [f["Fg"] for f in faces],
        }
        for i in range(n):
            for nm in ("aO", "aW", "aG"):
                exp = a[i][nm] + dt / dx * (F[nm][i] - F[nm][i + 1])
                worst = max(worst, abs(exp - b[i][nm]))
    return worst


def replay_budget(fr, dt, dx):
    """Per-phase transition budget: sum dx da == dt (F[0] - F[n])."""
    worst = 0.0
    for k in range(len(fr) - 1):
        a = fr[k]["cells"]
        b = fr[k + 1]["cells"]
        faces = fr[k + 1]["faces"]
        n = len(a)
        F = {
            "aO": [f["Fo"] for f in faces],
            "aW": [f["Fw"] for f in faces],
            "aG": [f["Fg"] for f in faces],
        }
        for nm in ("aO", "aW", "aG"):
            lhs = sum((b[i][nm] - a[i][nm]) * dx for i in range(n))
            rhs = dt * (F[nm][0] - F[nm][n])
            worst = max(worst, abs(lhs - rhs))
    return worst


def replay_formula(fr, slip_constant=None):
    """Recompute every interior face's Fo/Fw/Fg from published states.

    The transport step evaluates the flux on the pre-transport holdups (frame k
    cells) and on the slip / water-slip states updated at the top of that step
    (which the post-step frame k+1 reports)."""
    worst = 0.0
    for k in range(len(fr) - 1):
        A = fr[k]["cells"]
        B = fr[k + 1]["cells"]
        faces = fr[k + 1]["faces"]
        n = len(A)
        vm = faces[0]["vm"]
        for j in range(1, n):
            aL, aR = A[j - 1]["alpha"], A[j]["alpha"]
            fwL, fwR = A[j - 1]["water"], A[j]["water"]
            if slip_constant is None:
                dL, dR = B[j - 1]["s"], B[j]["s"]
            else:
                dL = dR = slip_constant
            swL, swR = B[j - 1]["wS"], B[j]["wS"]
            af = 0.5 * (aL + aR)
            fwf = 0.5 * (fwL + fwR)
            df = 0.5 * (dL + dR)
            swf = 0.5 * (swL + swR)
            vlf = vm - (1.0 - af) * df
            vgf = vm + af * df
            vwf = vlf + (1.0 - fwf) * swf
            vof = vlf - fwf * swf
            wL, wR = aL * fwL, aR * fwR
            oL, oR = aL * (1.0 - fwL), aR * (1.0 - fwR)
            gL, gR = 1.0 - aL, 1.0 - aR
            rg = (gL if vgf >= 0.0 else gR) * vgf
            rw = (wL if vwf >= 0.0 else wR) * vwf
            ro = (oL if vof >= 0.0 else oR) * vof
            delta = vm - (rg + rw + ro)
            pred = {
                "Fg": rg + 0.5 * (gL + gR) * delta,
                "Fw": rw + 0.5 * (wL + wR) * delta,
                "Fo": ro + 0.5 * (oL + oR) * delta,
            }
            for nm in ("Fo", "Fw", "Fg"):
                worst = max(worst, abs(pred[nm] - faces[j][nm]))
    return worst


def check_common(label, out, info, sealed):
    """Parts A-C shared by both decks; returns parsed frames."""
    frames = parse_frames(out)
    n = info["sections"]
    check(len(frames) >= 2, "%s: no frames parsed" % label)
    # frame shape: every frame has n cells; every frame after t=0 has n+1 faces
    check(all(len(f["cells"]) == n for f in frames),
          "%s: a frame does not carry %d cell rows" % (label, n))
    check(all(len(f["faces"]) == n + 1 for f in frames[1:]),
          "%s: a stepped frame does not carry %d face3 rows" % (label, n + 1))
    check(len(frames[0]["faces"]) == 0,
          "%s: the initial frame unexpectedly carries face3 rows" % label)

    # B: algebraic identities, every cell of every frame
    worst_sum = worst_aw = worst_cut = worst_bound = 0.0
    for f in frames:
        for c in f["cells"]:
            worst_sum = max(worst_sum, abs(c["aO"] + c["aW"] + c["aG"] - 1.0))
            worst_aw = max(worst_aw, abs(c["aW"] - c["wA"]))
            acap = c["alpha"]
            worst_cut = max(worst_cut,
                            abs(c["aW"] - acap * c["water"]))
            worst_bound = max(worst_bound, -c["aO"], -c["aW"], -c["aG"],
                              c["aO"] - 1.0, c["aW"] - 1.0, c["aG"] - 1.0)
    check(worst_bound <= 1e-15,
          "%s: a phase holdup left [0,1] by %.3e" % (label, worst_bound))
    check(worst_sum <= 1e-12,
          "%s: aO+aW+aG deviates from 1 by %.3e" % (label, worst_sum))
    check(worst_aw <= 1e-14,
          "%s: aW differs from the wA column by %.3e" % (label, worst_aw))
    check(worst_cut <= 1e-10,
          "%s: aW differs from alpha*water by %.3e" % (label, worst_cut))

    # B: face identities every frame after t=0
    worst_face = 0.0
    worst_vm = 0.0
    for f in frames[1:]:
        for fc in f["faces"]:
            worst_face = max(worst_face,
                             abs(fc["Fo"] + fc["Fw"] + fc["Fg"] - fc["vm"]))
            worst_vm = max(worst_vm, abs(fc["vm"] - f["vm"]))
    check(worst_face <= 1e-12,
          "%s: Fo+Fw+Fg != vm by %.3e" % (label, worst_face))
    check(worst_vm <= 1e-11,
          "%s: face3 vm differs from the t-line vm by %.3e" % (label, worst_vm))

    # B: boundary supplies
    worst_b0 = worst_bn = 0.0
    for k in range(1, len(frames)):
        f = frames[k]
        f0 = f["faces"][0]
        fn = f["faces"][-1]
        if sealed:
            worst_b0 = max(worst_b0, abs(f0["Fo"]), abs(f0["Fw"]), abs(f0["Fg"]))
            worst_bn = max(worst_bn, abs(fn["Fo"]), abs(fn["Fw"]), abs(fn["Fg"]))
        else:
            worst_b0 = max(worst_b0,
                           abs(f0["Fo"] - (1.0 - info["wfIn"]) * info["vsl"]),
                           abs(f0["Fw"] - info["wfIn"] * info["vsl"]),
                           abs(f0["Fg"] - info["vsg"]),
                           abs(f0["vm"] - (info["vsl"] + info["vsg"])))
            # fixed-pressure outlet upwinds the pre-transport cut (frame k-1)
            wlast = frames[k - 1]["cells"][-1]["water"]
            worst_bn = max(worst_bn, abs(fn["Fw"] - wlast * (fn["Fo"] + fn["Fw"])))
    if sealed:
        check(max(worst_b0, worst_bn) <= 1e-14,
              "%s: sealed boundary carries a phase flux (%.3e)" % (label, max(worst_b0, worst_bn)))
    else:
        check(worst_b0 <= 1e-12,
              "%s: phaseRates inlet supplies differ from vsl/vsg/wf (%.3e)" % (label, worst_b0))
        check(worst_bn <= 1e-9,
              "%s: outlet water flux differs from cut*liquid flux (%.3e)" % (label, worst_bn))

    # C: conservative replay and the face-flux rule
    worst_up = replay_update(frames, info["dt"], info["dx"])
    worst_bg = replay_budget(frames, info["dt"], info["dx"])
    slip_constant = None if info["closure"] in ("dynamic", "full") \
        else info["slipVelocity"]
    worst_fm = replay_formula(frames, slip_constant)
    check(worst_up <= 1e-11,
          "%s: phase update replay residual %.3e" % (label, worst_up))
    check(worst_bg <= 1e-11,
          "%s: per-phase budget residual %.3e" % (label, worst_bg))
    check(worst_fm <= 1e-9,
          "%s: face-flux rule replay residual %.3e" % (label, worst_fm))
    ok("%s: identities sum1 %.1e aw %.1e face %.1e vm %.1e | replay update "
       "%.1e budget %.1e flux-rule %.1e (%d frames x %d cells)"
       % (label, worst_sum, worst_aw, worst_face, worst_vm,
          worst_up, worst_bg, worst_fm, len(frames), n))
    return frames


line_src = open(CASE_LINE).read()
sealed_src = open(CASE_SEALED).read()
line_info = deck_info(line_src)
sealed_info = deck_info(sealed_src)

# -------------------------------------------------------------- A declarations
code, line_out = run_file(CASE_LINE, "line_true")
check(code == 0, "line deck failed: %s" % line_out[-300:])
code, sealed_out = run_file(CASE_SEALED, "sealed_true")
check(code == 0, "sealed deck failed: %s" % sealed_out[-300:])

for label, src, out, info in (("line", line_src, line_out, line_info),
                              ("sealed", sealed_src, sealed_out, sealed_info)):
    decl = [l for l in out.splitlines() if "twoFluid waterPhase:" in l]
    check(len(decl) == 1, "%s: waterPhase echo missing/duplicated" % label)
    want = ("twoFluid waterPhase: rhoWater %g drag %g threePhaseConservation true"
            % (info["rhoWater"], info["wpDrag"]))
    check(want in (decl[0] if decl else ""),
          "%s: echo mismatch: %r (want %r)" % (label, decl[:1], want))
    code, off_out = run_text(cut_key(src), label + "_off")
    check(code == 0, "%s off twin failed: %s" % (label, off_out[-300:]))
    code, false_out = run_text(false_key(src), label + "_false")
    check(code == 0, "%s false twin failed: %s" % (label, false_out[-300:]))
    check(false_out == off_out,
          "%s: threePhaseConservation false is not byte-identical to the removed key" % label)
    check("threePhaseConservation" not in off_out,
          "%s: block-free twin still mentions threePhaseConservation" % label)
    check("face3 " not in off_out,
          "%s: block-free twin still prints face3 rows" % label)
    off_cells = parse_frames(off_out)[0]["cells"] if parse_frames(off_out) else []
    check(len(off_cells) > 0 and all("aO" not in c and "aG" not in c for c in off_cells),
          "%s: block-free twin still prints aO/aG columns" % label)
    check(out != off_out, "%s: declared run is byte-identical to block-free twin" % label)
    ok("%s: echo + gated aO/aW/aG + face3 honoured; false == removed key bytes "
       "(%d bytes)" % (label, len(off_out)))

# ------------------------------------------------------- B/C both true runs
line_fr = check_common("line", line_out, line_info, sealed=False)
sealed_fr = check_common("sealed", sealed_out, sealed_info, sealed=True)

# ------------------------------------------------------- D sealed segregation
dx = sealed_info["dx"]
n = sealed_info["sections"]
inv = {nm: [sum(c[nm] for c in f["cells"]) * dx for f in sealed_fr]
       for nm in ("aO", "aW", "aG")}
for nm in ("aO", "aW", "aG"):
    spread = max(inv[nm]) - min(inv[nm])
    check(spread <= 1e-11,
          "sealed: %s inventory moves by %.3e" % (nm, spread))
cent = {nm: [sum(i * c[nm] for i, c in enumerate(f["cells"]))
             / max(sum(c[nm] for c in f["cells"]), 1e-300)
             for f in sealed_fr] for nm in ("aO", "aW", "aG")}
shiftW = cent["aW"][-1] - cent["aW"][0]
shiftO = cent["aO"][-1] - cent["aO"][0]
shiftG = cent["aG"][-1] - cent["aG"][0]
for seq, name, sign in ((cent["aG"], "gas", +1), (cent["aO"], "oil", -1),
                        (cent["aW"], "water", -1)):
    diffs = [seq[i + 1] - seq[i] for i in range(len(seq) - 1)]
    check(all(sign * d >= -1e-12 for d in diffs),
          "sealed: %s centroid is not monotone" % name)
rel = [cent["aW"][i] - cent["aO"][i] for i in range(len(sealed_fr))]
check(all(rel[i + 1] - rel[i] >= -1e-12 for i in range(len(rel) - 1)),
      "sealed: water-oil centroid gap decreases")
check(abs(shiftG) > 5e-3 and abs(shiftO) > 5e-3 and abs(shiftW) > 5e-3,
      "sealed: centroids barely moved (gas %.3e oil %.3e water %.3e)"
      % (shiftG, shiftO, shiftW))
ok("sealed: inventories invariant (spreads %.1e/%.1e/%.1e) and centroids move "
   "monotonically: gas %+.4f oil %+.4f water %+.4f cells"
   % (max(inv["aO"]) - min(inv["aO"]),
      max(inv["aW"]) - min(inv["aW"]),
      max(inv["aG"]) - min(inv["aG"]), shiftG, shiftO, shiftW))

# --------------------------------------------------------- E flowing front
last = line_fr[-1]["cells"]
wcut = [c["water"] for c in last]
check(wcut[0] > 0.25, "line: inlet cell did not enrich (cut %.6f)" % wcut[0])
check(all(wcut[i] >= wcut[i + 1] - 1e-9 for i in range(n - 1)),
      "line: final water-cut profile is not monotone: %s" % wcut)
check(all(abs(wcut[i] - line_info["water0"]) < 1e-6 for i in range(6, n - 1)),
      "line: the front ran past the middle of the line: %s" % wcut)
check(wcut[-1] < line_info["water0"] - 1e-5,
      "line: outlet water cut did not lag below the initial 0.2 (%.6f)" % wcut[-1])
code, line_off_out = run_text(cut_key(line_src), "line_off_b")
line_off_fr = parse_frames(line_off_out)
off_last = line_off_fr[-1]["cells"]
dif_w = max(abs(a["water"] - b["water"]) for a, b in zip(last, off_last))
dif_a = max(abs(a["alpha"] - b["alpha"]) for a, b in zip(last, off_last))
check(dif_w > 1e-5 and dif_a > 1e-5,
      "line: THCONS profile equals the default waterPhase twin (dw %.2e da %.2e)"
      % (dif_w, dif_a))
ok("line: wet-front profile %s, twin differs by dw %.2e da %.2e"
   % (" ".join("%.5f" % v for v in wcut[:4]) + " ... %.5f" % wcut[-1],
      dif_w, dif_a))

# ---------------------------------------------------------------- F refusals
refuse("rf_word", line_src.replace("threePhaseConservation true;",
                                   "threePhaseConservation maybe;"),
       "waterPhase threePhaseConservation must be true or false")
refuse("rf_num", line_src.replace("threePhaseConservation true;",
                                  "threePhaseConservation 1;"),
       "waterPhase threePhaseConservation must be true or false")
refuse("rf_zuber", line_src.replace("model dynamic;", "model zuber;"),
       "supports wallis and dynamic/full closures (zuber is not supported)")
refuse("rf_grav", sealed_src.replace("model wallis;",
                                     "model wallis;\n    gravitySlip true;"),
       "needs the plain closure drift (gravitySlip and stratified are not supported)")
refuse("rf_strat", sealed_src.replace("    stratified off;\n", ""),
       "needs the plain closure drift (gravitySlip and stratified are not supported)")
refuse("rf_sixeq", line_src.replace("closure\n{",
                                    "sixEquation\n{\n    enable true;\n}\n\nclosure\n{"),
       "waterPhase cannot be combined with sixEquation")
for blk in ("composition", "sand", "inhibitor"):
    src = line_src.replace("time\n{", blk + "\n{\n}\n\ntime\n{")
    refuse("rf_" + blk, src,
           "threePhaseConservation cannot be combined with %s{}" % blk)
ok("refusals: non-boolean word/number, zuber, gravitySlip, stratified, "
   "sixEquation and three content-rider blocks all loud")

shutil.rmtree(TMP, ignore_errors=True)
if FAILS:
    raise SystemExit("FAILED %d of %d checks" % (FAILS, NCHECK))
print("OK  three-phase conservation: %d checks, 0 failures" % NCHECK)
