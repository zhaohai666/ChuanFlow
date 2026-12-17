#!/usr/bin/env python3
"""Verify 5.499 VOF phase change / wall contact angle / wall film.

usage: check_vof_phase.py <chflow-vof> <evap.dict> <boil.dict> <contact.dict> <film.dict>

Every arm is re-derived independently in pure Python from the case files and
the written .vtu files (stdlib only):

  evaporation  interface heat-transfer rate mDot = h |grad alpha| (T - Tsat)/L
               on the solver's own written gradient, per-cell clamped update
               alpha' = alpha - dt mDot / rhoL compared with the initial and
               final .vtu, log bookkeeping (totalRate, transferred, expansion,
               liquid-mass balance), a no-phaseChange scalar twin (legacy
               fields only, alpha unchanged), a condensation twin (negative
               rate when T < Tsat), and loud refusals of malformed blocks.
  boiling      wall heat flux rate mDot = alpha q'' A_wall/(V L) on the declared
               patch only, exact final alpha, log bookkeeping, refusals.
  contact      wetting condition -n . nw = cos(theta) on every bottom-row
               interface cell (nw = (0,-1,0)), untouched cells elsewhere, the
               written curvature re-derived from the written nHat with the
               discrete face-divergence stencil, the cosTheta field, a 90 deg
               twin, a no-contact twin (no new fields / log), refusals.
  film         Nusselt + shear velocity, start/report log numbers, conservative
               volume, bounded thickness, front-speed bound, no upstream
               spread, VTU filmDelta/filmSpeed consistency, a shear-only twin,
               and refusals.
"""
import math
import os
import re
import subprocess
import sys
import tempfile

if len(sys.argv) != 6:
    raise SystemExit(__doc__)

EXE = os.path.abspath(sys.argv[1])
CASE = {k: os.path.abspath(p) for k, p in
        zip(("evap", "boil", "contact", "film"), sys.argv[2:6])}

fails = []
total = 0


def check(name, ok, detail=""):
    global total
    total += 1
    if not ok:
        fails.append(("%s %s" % (name, detail)).strip())


def close(name, got, want, rtol=1e-9, atol=1e-14):
    ok = abs(got - want) <= atol + rtol * abs(want)
    check(name, ok, "got %.12g want %.12g" % (got, want))


# --------------------------------------------------------------- dict ---
def read_file(path):
    with open(path) as fh:
        return fh.read()


def strip_comments(txt):
    return "\n".join(re.sub(r"//.*", "", line) for line in txt.splitlines())


def extract_block(txt, key):
    m = re.search(r"\b" + re.escape(key) + r"\s*\{", txt)
    if not m:
        raise SystemExit("missing %s{} block" % key)
    depth, i = 1, m.end()
    while i < len(txt) and depth:
        if txt[i] == "{":
            depth += 1
        elif txt[i] == "}":
            depth -= 1
        i += 1
    if depth:
        raise SystemExit("unbalanced %s{} block" % key)
    return txt[m.end():i - 1]


def remove_block(txt, key):
    m = re.search(r"\b" + re.escape(key) + r"\s*\{", txt)
    if not m:
        raise SystemExit("missing %s{} block" % key)
    depth, i = 1, m.end()
    while i < len(txt) and depth:
        if txt[i] == "{":
            depth += 1
        elif txt[i] == "}":
            depth -= 1
        i += 1
    return txt[:m.start()] + txt[i:]


def num(pattern, text):
    m = re.search(pattern, text)
    if not m:
        raise SystemExit("cannot read number matching %r" % pattern)
    return float(m.group(1))


def case_geometry(txt):
    blocks = extract_block(txt, "block")
    lo = [float(v) for v in re.search(r"min\s*\(([^)]*)\)", blocks).group(1).split()]
    hi = [float(v) for v in re.search(r"max\s*\(([^)]*)\)", blocks).group(1).split()]
    cells = [int(v) for v in re.search(r"cells\s*\(([^)]*)\)", blocks).group(1).split()]
    dx = [(hi[i] - lo[i]) / cells[i] for i in range(3)]
    vol = dx[0] * dx[1] * dx[2]
    return lo, hi, cells, dx, vol


# ---------------------------------------------------------------- vtu ---
def read_vtu(path):
    txt = read_file(path)
    arrays = {}
    for m in re.finditer(r"<DataArray([^>]*)>(.*?)</DataArray>", txt, re.S):
        name = re.search(r'Name="([^"]+)"', m.group(1))
        if name:
            arrays[name.group(1)] = [float(v) for v in m.group(2).split()]
    head = re.search(
        r'<DataArray type="Float64" NumberOfComponents="3" format="ascii">\s*(.*?)</DataArray>',
        txt, re.S)
    pts = [float(v) for v in head.group(1).split()]
    points = list(zip(pts[0::3], pts[1::3], pts[2::3]))
    conn = [int(v) for v in arrays["connectivity"]]
    off = [int(v) for v in arrays["offsets"]]
    centres, s = [], 0
    for o in off:
        cl = [points[v] for v in conn[s:o]]
        s = o
        centres.append(tuple(sum(q[i] for q in cl) / len(cl) for i in range(3)))
    nf = len(centres)
    fields = {}
    skip = ("connectivity", "offsets", "types", "faces")
    for name, v in arrays.items():
        if name in skip or len(v) % nf:
            continue
        if len(v) == nf:
            fields[name] = list(v)
        else:
            k = len(v) // nf
            fields[name] = [tuple(v[i * k:(i + 1) * k]) for i in range(nf)]
    return centres, fields


def run(exe, work, text, name="case.dict"):
    path = os.path.join(work, name)
    with open(path, "w") as fh:
        fh.write(text)
    proc = subprocess.run([exe, name], cwd=work, capture_output=True, text=True)
    return proc, proc.stdout + proc.stderr


def reject(exe, work, label, text, needle):
    p, out = run(exe, work, text, "reject.dict")
    check("reject " + label, p.returncode != 0 and needle in out,
          "rc=%d out=%s" % (p.returncode, out.strip()[:200]))


def mag3(v):
    return math.sqrt(sum(x * x for x in v))


def vmax(field):
    return max(abs(v) for v in field)


# ============================================================== phase ===
def verify_evap(work):
    txt = strip_comments(read_file(CASE["evap"]))
    lo, hi, cells, dx, vol = case_geometry(txt)
    p, out = run(EXE, work, txt, "evap.dict")
    check("evap runs", p.returncode == 0, out)
    if p.returncode != 0:
        return
    centres, f0 = read_vtu(os.path.join(work, "initial_vof_phase_evap.vtu"))
    _, f1 = read_vtu(os.path.join(work, "out_vof_phase_evap.vtu"))
    n = len(centres)
    for name in ("alpha", "mDot", "T", "gradAlphaPhase", "nHat", "kappa"):
        check("evap final has %s" % name, name in f1, "missing")
        check("evap initial has %s" % name, name in f0, "missing")
    if any(name not in f1 or name not in f0
           for name in ("alpha", "mDot", "T", "gradAlphaPhase")):
        return

    pc = strip_comments(extract_block(txt, "phaseChange"))
    L = num(r"latentHeat\s+([0-9.eE+-]+);", pc)
    Tsat = num(r"Tsat\s+([0-9.eE+-]+);", pc)
    h = num(r"heatTransfer\s+([0-9.eE+-]+);", pc)
    rhoL = num(r"rhoLiquid\s+([0-9.eE+-]+);", pc)
    rhoV = num(r"rhoVapour\s+([0-9.eE+-]+);", pc)
    dt = num(r"dt\s+([0-9.eE+-]+);", strip_comments(extract_block(txt, "time")))
    tf = extract_block(pc, "temperatureField")
    T0 = num(r"T0\s+([0-9.eE+-]+);", tf)
    grad = [float(v) for v in re.search(r"gradient\s*\(([^)]*)\)", tf).group(1).split()]
    ref = ([float(v) for v in re.search(r"reference\s*\(([^)]*)\)", tf).group(1).split()]
           if re.search(r"reference\s*\(", tf) else [0.0, 0.0, 0.0])

    # --- imposed temperature field on every written cell centre
    Terr = 0.0
    for i, c in enumerate(centres):
        want = T0 + sum(grad[k] * (c[k] - ref[k]) for k in range(3))
        Terr = max(Terr, abs(f1["T"][i] - want))
        close("evap T cell %d" % i, f1["T"][i], want, 1e-11, 1e-10)
    check("evap T varies across domain", vmax(f1["T"]) - min(f1["T"]) > 1.0)

    # --- per-cell rate and update
    mDot = f1["mDot"]
    a0, a1 = f0["alpha"], f1["alpha"]
    gmax = vmax([mag3(v) for v in f1["gradAlphaPhase"]])
    check("evap gradAlpha nonzero", gmax > 0.0)
    cap = dt / rhoL
    scale = max(vmax(mDot), 1e-30)
    worst_rate = worst_alpha = 0.0
    for i in range(n):
        raw = h * mag3(f1["gradAlphaPhase"][i]) * (f1["T"][i] - Tsat) / L
        want = max(raw, 0.0)
        lim = max(a0[i], 0.0) / cap
        if want > lim:
            want = lim
        worst_rate = max(worst_rate, abs(mDot[i] - want))
        want_a = min(1.0, max(0.0, a0[i] - cap * mDot[i]))
        worst_alpha = max(worst_alpha, abs(a1[i] - want_a))
        check("evap mDot non-negative cell %d" % i, mDot[i] >= 0.0)
        check("evap alpha final bounded cell %d" % i, -1e-12 <= a1[i] <= 1.0 + 1e-12)
    check("evap mDot follows h|grad|(T-Tsat)/L", worst_rate <= 1e-10 * scale + 1e-15,
          "worst %.6g of %.6g" % (worst_rate, scale))
    check("evap final alpha equals clamped update",
          worst_alpha <= 1e-11 * max(1.0, vmax(a0)) + 1e-14,
          "worst %.6g" % worst_alpha)
    check("evap evaporates some liquid", sum(a1) < sum(a0),
          "sum %.12g -> %.12g" % (sum(a0), sum(a1)))

    # --- log bookkeeping
    m = re.search(
        r"vof phaseChange t ([0-9.eE+-]+) totalRate ([0-9.eE+-]+)"
        r" transferred ([0-9.eE+-]+) expansion ([0-9.eE+-]+) cells (\d+)"
        r" limited (\d+) alphaMin ([0-9.eE+-]+) alphaMax ([0-9.eE+-]+)", out)
    check("evap phaseChange log line", m is not None, "missing")
    if m:
        total_rate = float(m.group(2))
        transferred = float(m.group(3))
        expansion = float(m.group(4))
        limited = int(m.group(6))
        rate_sum = sum(mDot[i] * vol for i in range(n))
        close("evap logged totalRate = sum(mDot V)", total_rate, rate_sum, 1e-10, 1e-15)
        close("evap transferred = dt*totalRate", transferred, dt * total_rate, 1e-11, 1e-16)
        close("evap expansion = dt*rate*(1/rhoV-1/rhoL)", expansion,
              dt * total_rate * (1.0 / rhoV - 1.0 / rhoL), 1e-10, 1e-16)
        check("evap limited count zero here", limited == 0, "limited=%d" % limited)
        vol0 = sum(a0) * vol
        vol1 = sum(a1) * vol
        close("evap liquid mass balance", (vol0 - vol1) * rhoL, transferred,
              1e-10, 1e-16)
        close("evap reported alphaMin", float(m.group(7)), min(a1), 1e-10, 1e-14)
        close("evap reported alphaMax", float(m.group(8)), max(a1), 1e-10, 1e-14)
    check("evap start log", "vof phaseChange: model evaporation" in out, out[:120])

    # --- legacy twin: dropping the block keeps only the legacy fields
    twin = remove_block(txt, "phaseChange")
    tp, tout = run(EXE, work, twin, "evap_twin.dict")
    check("evap twin runs", tp.returncode == 0, tout)
    if tp.returncode == 0:
        _, tf0 = read_vtu(os.path.join(work, "out_vof_phase_evap.vtu"))
        for name in ("mDot", "T", "gradAlphaPhase"):
            check("evap twin has no %s field" % name, name not in tf0,
                  "leaked into legacy path")
        check("evap twin fields are legacy",
              set(tf0.keys()) == {"alpha", "nHat", "kappa"},
              "fields=%s" % sorted(tf0.keys()))
        check("evap twin no phaseChange log", "phaseChange" not in tout, tout[:160])
        for i in range(n):
            close("evap twin alpha unchanged cell %d" % i, tf0["alpha"][i], a0[i],
                  1e-12, 1e-15)

    # --- condensation twin: T below Tsat everywhere -> negative rate
    cond = txt.replace("model      evaporation;", "model      condensation;", 1)
    cond = cond.replace("T0        390.0;", "T0        360.0;", 1)
    cp, cout = run(EXE, work, cond, "evap_cond.dict")
    check("condensation twin runs", cp.returncode == 0, cout)
    if cp.returncode == 0:
        _, cf0 = read_vtu(os.path.join(work, "initial_vof_phase_evap.vtu"))
        _, cf1 = read_vtu(os.path.join(work, "out_vof_phase_evap.vtu"))
        check("condensation log model", "vof phaseChange: model condensation" in cout)
        cm = re.search(
            r"vof phaseChange t [0-9.eE+-]+ totalRate ([0-9.eE+-]+)"
            r" transferred ([0-9.eE+-]+) expansion ([0-9.eE+-]+)", cout)
        check("condensation log line", cm is not None)
        if cm:
            check("condensation totalRate negative", float(cm.group(1)) < 0.0,
                  cm.group(1))
            check("condensation transferred negative", float(cm.group(2)) < 0.0)
            check("condensation expansion negative", float(cm.group(3)) < 0.0)
        worst = 0.0
        for i in range(n):
            raw = h * mag3(cf1["gradAlphaPhase"][i]) * (cf1["T"][i] - Tsat) / L
            want = min(raw, 0.0)
            lim = -max(1.0 - cf0["alpha"][i], 0.0) / cap
            if want < lim:
                want = lim
            worst = max(worst, abs(cf1["mDot"][i] - want))
            check("condensation mDot non-positive cell %d" % i,
                  cf1["mDot"][i] <= 0.0)
        check("condensation mDot formula", worst <= 1e-10 * max(vmax(cf1["mDot"]), 1e-30) + 1e-15,
              "worst %.6g" % worst)
        check("condensation adds liquid", sum(cf1["alpha"]) > sum(cf0["alpha"]))

    # --- refusals
    reject(EXE, work, "evap unknown model",
           txt.replace("model      evaporation;", "model      sublimation;", 1),
           "model must be evaporation, condensation or boiling")
    reject(EXE, work, "evap negative latentHeat",
           txt.replace("latentHeat 2.26e6;", "latentHeat -1;", 1),
           "latentHeat must be positive")
    reject(EXE, work, "evap zero heatTransfer",
           txt.replace("heatTransfer 1.0e7;", "heatTransfer 0;", 1),
           "heatTransfer must be positive")
    reject(EXE, work, "evap missing Tsat",
           txt.replace("Tsat       373.15;", "", 1), "needs Tsat")
    reject(EXE, work, "evap bad temperature type",
           txt.replace("type      linear;", "type      constant;", 1),
           "temperatureField type must be linear")
    reject(EXE, work, "evap negative rhoLiquid",
           txt.replace("rhoLiquid  958.0;", "rhoLiquid -5;", 1),
           "rhoLiquid must be positive")


def verify_boil(work):
    txt = strip_comments(read_file(CASE["boil"]))
    lo, hi, cells, dx, vol = case_geometry(txt)
    p, out = run(EXE, work, txt, "boil.dict")
    check("boiling runs", p.returncode == 0, out)
    if p.returncode != 0:
        return
    centres, f0 = read_vtu(os.path.join(work, "initial_vof_phase_boil.vtu"))
    _, f1 = read_vtu(os.path.join(work, "out_vof_phase_boil.vtu"))
    n = len(centres)
    for name in ("alpha", "mDot"):
        check("boiling final has %s" % name, name in f1)
        check("boiling initial has %s" % name, name in f0)
    check("boiling writes no T/grad field",
          "T" not in f1 and "gradAlphaPhase" not in f1,
          "extra fields: %s" % sorted(f1.keys()))
    if "mDot" not in f1:
        return
    pc = strip_comments(extract_block(txt, "phaseChange"))
    L = num(r"latentHeat\s+([0-9.eE+-]+);", pc)
    rhoL = num(r"rhoLiquid\s+([0-9.eE+-]+);", pc)
    rhoV = num(r"rhoVapour\s+([0-9.eE+-]+);", pc)
    q = num(r"heatFlux\s+([0-9.eE+-]+);", pc)
    dt = num(r"dt\s+([0-9.eE+-]+);", strip_comments(extract_block(txt, "time")))
    a0, a1, mDot = f0["alpha"], f1["alpha"], f1["mDot"]
    Awall = dx[0] * dx[2] / (dx[0] * dx[1] * dx[2] / (dx[0] * dx[1] * dx[2]))
    # bottom face area per cell: dx*dz; V = dx*dy*dz -> A/V = 1/dy
    dy = dx[1]
    cap = dt / rhoL
    worst = 0.0
    bottom_cells = 0
    for i, c in enumerate(centres):
        is_bottom = abs(c[1] - (lo[1] + 0.5 * dy)) < 1e-9
        if is_bottom:
            bottom_cells += 1
            raw = a0[i] * q / (dy * L)
            want = min(raw, max(a0[i], 0.0) / cap)
        else:
            want = 0.0
        worst = max(worst, abs(mDot[i] - want))
        check("boiling off-wall mDot zero cell %d" % i,
              (abs(mDot[i]) <= 1e-30) if not is_bottom else mDot[i] >= 0.0)
    check("boiling bottom row has 16 cells", bottom_cells == cells[0])
    check("boiling rate follows alpha*q/(dy*L)",
          worst <= 1e-10 * max(vmax(mDot), 1e-30) + 1e-20,
          "worst %.6g" % worst)
    worst_a = 0.0
    for i in range(n):
        want_a = min(1.0, max(0.0, a0[i] - cap * mDot[i]))
        worst_a = max(worst_a, abs(a1[i] - want_a))
    check("boiling final alpha equals clamped update", worst_a <= 1e-11 + 1e-14,
          "worst %.6g" % worst_a)
    check("boiling removes liquid", sum(a1) < sum(a0))
    m = re.search(
        r"vof phaseChange t [0-9.eE+-]+ totalRate ([0-9.eE+-]+)"
        r" transferred ([0-9.eE+-]+) expansion ([0-9.eE+-]+) cells (\d+)"
        r" limited (\d+)", out)
    check("boiling phaseChange log line", m is not None)
    if m:
        rate_sum = sum(mDot[i] * vol for i in range(n))
        close("boiling totalRate = sum(mDot V)", float(m.group(1)), rate_sum,
              1e-10, 1e-16)
        close("boiling transferred = dt*totalRate", float(m.group(2)),
              dt * float(m.group(1)), 1e-11, 1e-16)
        close("boiling expansion", float(m.group(3)),
              dt * float(m.group(1)) * (1.0 / rhoV - 1.0 / rhoL), 1e-10, 1e-16)
        close("boiling liquid mass balance", (sum(a0) - sum(a1)) * vol * rhoL,
              float(m.group(2)), 1e-8, 1e-16)
        check("boiling not limited", int(m.group(5)) == 0, m.group(5))
    check("boiling start log", "vof phaseChange: model boiling" in out)
    reject(EXE, work, "boiling unknown patch",
           txt.replace("patch      bottom;", "patch      nowhere;", 1),
           "no patch named")
    reject(EXE, work, "boiling negative heatFlux",
           txt.replace("heatFlux   5.0e5;", "heatFlux   -1;", 1),
           "heatFlux must be positive")
    reject(EXE, work, "boiling negative rhoVapour",
           txt.replace("rhoVapour  0.6;", "rhoVapour  -1;", 1),
           "rhoVapour must be positive")


# ============================================================ contact ===
def contact_curvature(centres, nHat, dx, lo):
    """Replicate vof::interfaceCurvature on the uniform rectilinear grid."""
    grid = {}
    for i, c in enumerate(centres):
        ix = int(round((c[0] - lo[0]) / dx[0] - 0.5))
        iy = int(round((c[1] - lo[1]) / dx[1] - 0.5))
        grid[(ix, iy)] = i
    nx = max(k[0] for k in grid) + 1
    ny = max(k[1] for k in grid) + 1
    vol = dx[0] * dx[1] * dx[2]
    k = [0.0] * len(centres)
    for ix in range(nx):
        for iy in range(ny):
            if (ix, iy) not in grid:
                continue
            o = grid[(ix, iy)]
            # internal faces to +x and +y neighbours; owner is the lower cell
            for (jx, jy, sf) in (
                (ix + 1, iy, (dx[1] * dx[2], 0.0, 0.0)),
                (ix, iy + 1, (0.0, dx[0] * dx[2], 0.0)),
            ):
                if (jx, jy) not in grid:
                    continue
                nb = grid[(jx, jy)]
                if mag3(nHat[o]) == 0.0 or mag3(nHat[nb]) == 0.0:
                    continue
                nf = [0.5 * (nHat[o][k] + nHat[nb][k]) for k in range(3)]
                s = sum(nf[k] * sf[k] for k in range(3))
                k[o] += (s - sum(nHat[o][k] * sf[k] for k in range(3))) / vol
                k[nb] -= (s - sum(nHat[nb][k] * sf[k] for k in range(3))) / vol
    return k


def verify_contact(work):
    txt = strip_comments(read_file(CASE["contact"]))
    lo, hi, cells, dx, vol = case_geometry(txt)
    p, out = run(EXE, work, txt, "contact.dict")
    check("contact runs", p.returncode == 0, out)
    if p.returncode != 0:
        return
    centres, f0 = read_vtu(os.path.join(work, "initial_vof_contact.vtu"))
    _, f1 = read_vtu(os.path.join(work, "out_vof_contact.vtu"))
    n = len(centres)
    for name in ("alpha", "nHat", "kappa", "cosTheta"):
        check("contact has %s" % name, name in f1)
    if "nHat" not in f1 or "cosTheta" not in f1:
        return
    m = re.search(
        r"vof contactAngle: walls (\d+) \[bottom 60\] deg cells (\d+)"
        r" meanCos ([0-9.eE+-]+) maxDev ([0-9.eE+-]+)", out)
    check("contactAngle log line", m is not None, "missing")
    N = None
    if m:
        N = int(m.group(2))
        check("contact cells reported", N > 0, "cells=%d" % N)
        close("contact meanCos = cos60", float(m.group(3)), 0.5, 1e-12, 1e-14)
        check("contact maxDev = 0", float(m.group(4)) <= 1e-12, m.group(4))

    nHat, cosT = f1["nHat"], f1["cosTheta"]
    count = 0
    for i, c in enumerate(centres):
        on_wall = abs(c[1] - (lo[1] + 0.5 * dx[1])) < 1e-9
        is_iface = mag3(nHat[i]) > 0.0
        if on_wall and is_iface:
            count += 1
            close("contact wall nHat_y cell %d" % i, nHat[i][1], 0.5, 1e-12, 1e-14)
            close("contact wall nHat unit cell %d" % i, mag3(nHat[i]), 1.0, 1e-12, 1e-14)
            check("contact wall nHat_z zero cell %d" % i, abs(nHat[i][2]) < 1e-12)
            close("contact cosTheta cell %d" % i, cosT[i], nHat[i][1], 1e-12, 1e-14)
            close("contact cosTheta = cos60 cell %d" % i, cosT[i], 0.5, 1e-12, 1e-14)
        else:
            check("contact cosTheta zero off-contact cell %d" % i,
                  abs(cosT[i]) <= 1e-15, "%.6g" % cosT[i])
    check("contact cells match log", N is None or count == N,
          "count=%d log=%s" % (count, N))

    # curvature re-derived from the written (contact-modified) normals
    kref = contact_curvature(centres, nHat, dx, lo)
    worst = max(abs(kref[i] - f1["kappa"][i]) for i in range(n))
    kmax = max(vmax(f1["kappa"]), 1e-12)
    check("contact curvature from written nHat", worst <= 1e-9 * kmax + 1e-12,
          "worst %.6g of %.6g" % (worst, kmax))

    # twin without contactAngle: raw normals, no new fields
    twin = remove_block(txt, "contactAngle")
    tp, tout = run(EXE, work, twin, "contact_twin.dict")
    check("contact twin runs", tp.returncode == 0, tout)
    if tp.returncode == 0:
        _, tf = read_vtu(os.path.join(work, "out_vof_contact.vtu"))
        check("contact twin has no cosTheta", "cosTheta" not in tf)
        check("contact twin fields legacy", set(tf.keys()) == {"alpha", "nHat", "kappa"},
              "fields=%s" % sorted(tf.keys()))
        check("contact twin no angle log", "contactAngle" not in tout)
        diff = 0.0
        offdiff = 0.0
        lowest = lo[1] + 0.5 * dx[1]
        for i, c in enumerate(centres):
            d = mag3([nHat[i][k] - tf["nHat"][i][k] for k in range(3)])
            if abs(c[1] - lowest) < 1e-9 and mag3(nHat[i]) > 0:
                diff = max(diff, d)
            else:
                offdiff = max(offdiff, d)
        check("contact changes wall-cell normals", diff > 0.01, "max diff %.6g" % diff)
        check("contact leaves other cells untouched", offdiff <= 1e-12,
              "max off-wall diff %.6g" % offdiff)

    # 90 deg twin: neutral wetting, nHat_y = 0 at wall interface cells
    t90 = txt.replace("bottom { angle 60; }", "bottom { angle 90; }", 1)
    p90, o90 = run(EXE, work, t90, "contact90.dict")
    check("contact 90 twin runs", p90.returncode == 0, o90)
    if p90.returncode == 0:
        _, f90 = read_vtu(os.path.join(work, "out_vof_contact.vtu"))
        m90 = re.search(r"meanCos ([0-9.eE+-]+) maxDev ([0-9.eE+-]+)", o90)
        check("contact 90 log", m90 is not None)
        if m90:
            check("contact 90 meanCos ~ 0", abs(float(m90.group(1))) <= 1e-10,
                  m90.group(1))
        cnt90 = 0
        for i, c in enumerate(centres):
            if abs(c[1] - (lo[1] + 0.5 * dx[1])) < 1e-9 and mag3(f90["nHat"][i]) > 0:
                cnt90 += 1
                check("contact 90 nHat_y zero cell %d" % i,
                      abs(f90["nHat"][i][1]) <= 1e-12, "%.6g" % f90["nHat"][i][1])
        check("contact 90 has wall cells", cnt90 > 0)
        d60_90 = max(mag3([nHat[i][k] - f90["nHat"][i][k] for k in range(3)])
                     for i in range(n))
        check("contact 60 differs from 90", d60_90 > 0.05, "%.6g" % d60_90)

    reject(EXE, work, "contact angle 200",
           txt.replace("angle 60;", "angle 200;", 1),
           "angle must lie in [0, 180] degrees")
    reject(EXE, work, "contact unknown wall",
           txt.replace("bottom { angle 60; }", "nowall { angle 60; }", 1),
           "no patch named")
    reject(EXE, work, "contact missing angle",
           txt.replace("bottom { angle 60; }", "bottom { }", 1),
           "needs angle")


# =============================================================== film ===
def film_params(txt):
    fc = strip_comments(extract_block(txt, "film"))
    rho = num(r"rho\s+([0-9.eE+-]+);", fc)
    mu = num(r"mu\s+([0-9.eE+-]+);", fc)
    g = num(r"gravity\s+([0-9.eE+-]+);", fc)
    shear = num(r"shear\s+([0-9.eE+-]+);", fc)
    thick = num(r"thickness\s+([0-9.eE+-]+);", fc)
    dirv = [float(v) for v in re.search(r"direction\s*\(([^)]*)\)", fc).group(1).split()]
    gdir = [float(v) for v in re.search(r"gravityDir\s*\(([^)]*)\)", fc).group(1).split()]
    ref = [float(v) for v in re.search(r"reference\s*\(([^)]*)\)", fc).group(1).split()]
    band = extract_block(fc, "band")
    start = num(r"start\s+([0-9.eE+-]+);", band)
    end = num(r"end\s+([0-9.eE+-]+);", band)
    dt = num(r"dt\s+([0-9.eE+-]+);", strip_comments(extract_block(txt, "time")))
    endt = num(r"endTime\s+([0-9.eE+-]+);", strip_comments(extract_block(txt, "time")))
    dm = mag3(dirv)
    gm = mag3(gdir)
    dirv = [v / dm for v in dirv]
    gdir = [v / gm for v in gdir]
    gt = g * sum(gdir[k] * dirv[k] for k in range(3))
    u = lambda d: rho * gt * d * d / (3.0 * mu) + shear * d / (2.0 * mu)
    return dict(rho=rho, mu=mu, g=g, shear=shear, thick=thick, dir=dirv,
                ref=ref, start=start, end=end, dt=dt, endt=endt, gt=gt, u=u)


def verify_film(work, shear_only=False):
    tag = "film-shear" if shear_only else "film"
    txt = strip_comments(read_file(CASE["film"]))
    if shear_only:
        txt = txt.replace("gravity    9.81;", "gravity    0;", 1)
        txt = txt.replace("shear      0;", "shear      0.05;", 1)
        txt = txt.replace("output\n{\n    vtk out_vof_film.vtu;\n}",
                          "output\n{\n    vtk out_vof_film_shear.vtu;\n}", 1)
    fp = film_params(txt)
    lo, hi, cells, dx, vol = case_geometry(txt)
    p, out = run(EXE, work, txt, tag + ".dict")
    check(tag + " runs", p.returncode == 0, out)
    if p.returncode != 0:
        return
    dy = dx[1]
    A = dy * dx[2]
    nWet0 = sum(1 for j in range(cells[1])
                if fp["start"] <= 1.0 - (j + 0.5) * dy <= fp["end"])
    vol0 = nWet0 * fp["thick"] * A
    u0 = fp["u"](fp["thick"])
    ms = re.search(
        r"vof film start: patch left faces (\d+) wetFaces (\d+) thickness"
        r" ([0-9.eE+-]+) volume ([0-9.eE+-]+) uMax ([0-9.eE+-]+)", out)
    check(tag + " start log", ms is not None)
    if ms:
        check(tag + " wetFaces", int(ms.group(2)) == nWet0,
              "%s vs %d" % (ms.group(2), nWet0))
        close(tag + " start volume", float(ms.group(4)), vol0, 1e-12, 1e-20)
        close(tag + " start uMax", float(ms.group(5)), u0, 1e-10, 1e-15)
    lines = re.findall(
        r"vof film t ([0-9.eE+-]+) vol ([0-9.eE+-]+) volErr ([0-9.eE+-]+)"
        r" min ([0-9.eE+-]+) max ([0-9.eE+-]+) mean ([0-9.eE+-]+)"
        r" uMax ([0-9.eE+-]+) maxCourant ([0-9.eE+-]+) substeps (\d+)"
        r" active (\d+)", out)
    check(tag + " report lines", len(lines) >= 1)
    area_patch = cells[1] * A
    for L in lines:
        t, v, ve, mn, mx, mean, umx, cour, sub, act = (
            float(L[0]), float(L[1]), float(L[2]), float(L[3]), float(L[4]),
            float(L[5]), float(L[6]), float(L[7]), int(L[8]), int(L[9]))
        close(tag + " vol conserved t=%g" % t, v, vol0, 1e-12, 1e-20)
        check(tag + " volErr ~0 t=%g" % t, abs(ve) <= 1e-12, ve)
        check(tag + " thickness bounded t=%g" % t, 0.0 <= mn and mx <= fp["thick"] * (1 + 1e-12),
              "min %.6g max %.6g" % (mn, mx))
        close(tag + " mean = vol/area t=%g" % t, mean, vol0 / area_patch, 1e-11, 1e-18)
        check(tag + " substeps t=%g" % t, sub >= 1)
        check(tag + " courant <= 0.5 t=%g" % t, cour <= 0.5 + 1e-9, cour)
        check(tag + " active positive t=%g" % t, act >= nWet0, act)

    vtu = "out_vof_film_shear.vtu" if shear_only else "out_vof_film.vtu"
    centres, f = read_vtu(os.path.join(work, vtu))
    for key in ("filmDelta", "filmSpeed"):
        check(tag + " vtu has %s" % key, key in f)
    if "filmDelta" not in f:
        return
    fd, fs = f["filmDelta"], f["filmSpeed"]
    if "filmSpeed" not in f:
        return
    n = len(centres)
    wall_cells = 0
    vol_vtu = 0.0
    wet = []
    for i, c in enumerate(centres):
        is_left = abs(c[0] - (lo[0] + 0.5 * dx[0])) < 1e-9
        if not is_left:
            check(tag + " filmDelta zero off-wall cell %d" % i, fd[i] == 0.0,
                  "%.6g" % fd[i])
            check(tag + " filmSpeed zero off-wall cell %d" % i, fs[i] == 0.0)
            continue
        wall_cells += 1
        vol_vtu += fd[i] * A
        s = sum((c[k] - fp["ref"][k]) * fp["dir"][k] for k in range(3))
        if fd[i] > 0:
            wet.append((s, fd[i], i))
            want_u = fp["u"](fd[i])
            close(tag + " filmSpeed cell %d" % i, fs[i], want_u, 1e-11, 1e-15)
            check(tag + " max thickness bound cell %d" % i,
                  fd[i] <= fp["thick"] * (1 + 1e-12), "%.12g" % fd[i])
        else:
            check(tag + " filmSpeed zero dry cell %d" % i, abs(fs[i]) <= 1e-15)
    check(tag + " wall cells count", wall_cells == cells[1])
    close(tag + " vtu volume conserved", vol_vtu, vol0, 1e-12, 1e-20)

    # --- exact discrete replication of the conservative upwind film sweep:
    # faces ordered by s along the wall; edges connect consecutive s cells with
    # edge length dz (the shared edge along z), face area dy*dz.
    s_cells = []
    for i, c in enumerate(centres):
        if abs(c[0] - (lo[0] + 0.5 * dx[0])) < 1e-9:
            s = sum((c[k] - fp["ref"][k]) * fp["dir"][k] for k in range(3))
            s_cells.append((s, i))
    s_cells.sort()
    nsteps = int(round(fp["endt"] / fp["dt"]))
    pitch = dy
    substeps = max(1, int(math.ceil(u0 * fp["dt"] / pitch / 0.5)))
    dt_sub = fp["dt"] / substeps
    edge_len = dx[2]
    delta_ref = [fp["thick"] if fp["start"] <= sv <= fp["end"] else 0.0
                 for sv, _ in s_cells]
    for _ in range(nsteps):
        for _ in range(substeps):
            old = delta_ref[:]
            for k in range(len(s_cells) - 1):
                u = fp["u"](old[k])
                q = u * old[k] * edge_len
                delta_ref[k] -= dt_sub * q / A
                delta_ref[k + 1] += dt_sub * q / A
    worst = 0.0
    for k, (sv, i) in enumerate(s_cells):
        worst = max(worst, abs(fd[i] - delta_ref[k]))
    check(tag + " vtu matches conservative upwind sweep",
          worst <= 1e-11 * fp["thick"] + 1e-18,
          "worst %.6g" % worst)
    check(tag + " moves downstream", delta_ref != [
        fp["thick"] if fp["start"] <= sv <= fp["end"] else 0.0 for sv, _ in s_cells])
    if not shear_only:
        check("film does move downstream", any(0 < d < fp["thick"] for _, d, _ in wet),
              "no partially filled front face")
    # shear twin: gravity 0 leaves only the shear term
    if shear_only:
        gt = fp["gt"]
        check("shear twin gravity term zero", abs(gt) < 1e-15, gt)
        close("shear twin u0", u0, fp["shear"] * fp["thick"] / (2.0 * fp["mu"]),
              1e-12, 1e-18)


def verify_film_rejects(work):
    txt = strip_comments(read_file(CASE["film"]))
    reject(EXE, work, "film negative thickness",
           txt.replace("thickness  1.0e-4;", "thickness  -1;", 1),
           "thickness must be positive")
    reject(EXE, work, "film unknown patch",
           txt.replace("patch      left;", "patch      nowhere;", 1),
           "no patch named")
    reject(EXE, work, "film zero direction",
           txt.replace("direction  (0 -1 0);", "direction  (0 0 0);", 1),
           "direction is zero")
    rev = txt.replace("direction  (0 -1 0);", "direction  (0 1 0);", 1)
    rev = rev.replace("reference  (0 1 0);", "reference  (0 0 0);", 1)
    reject(EXE, work, "film reversed direction", rev, "velocity is negative")
    reject(EXE, work, "film band reversed",
           txt.replace("start 0.1;", "start 0.4;", 1).replace("end   0.4;", "end 0.1;", 1),
           "band end must not precede start")
    reject(EXE, work, "film negative mu",
           txt.replace("mu         1.0e-3;", "mu         -1;", 1),
           "mu must be finite and positive")
    combined = txt.replace("film\n{", "velocity\n{\n    type uniform;\n    U (0 0 0);\n}\n\nfilm\n{", 1)
    reject(EXE, work, "film with velocity",
           combined, "film{} is a standalone mode")


def main():
    work = tempfile.mkdtemp(prefix="chflow_vof_phase_")
    try:
        verify_evap(work)
        verify_boil(work)
        verify_contact(work)
        verify_film(work)
        verify_film(work, shear_only=True)
        verify_film_rejects(work)
    finally:
        pass
    if fails:
        print("FAILED %d checks:" % len(fails))
        for f in fails[:40]:
            print("  -", f)
        sys.exit(1)
    print("check_vof_phase: all %d checks passed" % total)


if __name__ == "__main__":
    main()
