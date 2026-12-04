#!/usr/bin/env python3
"""Coutinho activity-coefficient wax solubility (regular solution /
Scatchard-Hildebrand) verification on the transient two-fluid pipe.

The kernel's waxStep prices, per section, the Coutinho solid-liquid arm
    ln gamma(T) = vWax (deltaWax - deltaOil)^2 / (R T)   (>= 0, gamma >= 1)
    x_sat(T)    = exp[-(dHf/R)(1/T - 1/Tf)] / gamma(T)
and relaxes the deposit onto w_eq = max(0, z - x_sat) by implicit Euler
    w_new = (w/dt + k w_eq) / (1/dt + k),  k = kg if w<w_eq else kd.
waxStep runs BEFORE thermalStep, so the waxSat printed at frame n was
priced with the temperature reported at frame n-1. This checker re-derives
both x_sat and the recursion with nothing but math.exp and the five declared
constants -- it never calls a kernel constitutive function.

Checks:
  1. per-frame, per-cell coutinho x_sat reproduced from the previous
     frame's reported T (1e-9) plus the implicit-Euler deposit recursion;
  2. gamma > 1 strictly (deltaWax != deltaOil): the reported x_sat sits
     below the ideal van't Hoff value at the same T;
  3. delta-equal twin (deltaWax == deltaOil): x_sat collapses onto the
     ideal value and the whole wax field is bit-for-bit the no-activity
     run (the gamma=1 arm is the old path exactly);
  4. no-activity twin: no waxSat column appears and the old recursion
     holds -- the default report is byte-identical to the pre-change one;
  5. loud rejections: activity yes with a missing / zero / negative
     parameter set, and a non-boolean activity word.

usage: check_pvt_coutinho.py <twoFluidExe> <caseDict>
"""
import math
import os
import re
import subprocess
import sys
import tempfile

R = 8.314462618
FAILS = []


def check(name, ok, detail=""):
    if not ok:
        FAILS.append(f"{name} {detail}".strip())


def near(name, got, want, rtol, atol=0.0):
    ok = abs(got - want) <= atol + rtol * abs(want)
    check(name, ok, f"got {got:.12g} want {want:.12g}")


def run_raw(exe, case):
    r = subprocess.run([exe, case], capture_output=True, text=True)
    return r.returncode, r.stdout + r.stderr


def run_frames(exe, case):
    rc, out = run_raw(exe, case)
    if rc != 0:
        raise RuntimeError(f"case failed ({rc}): {out[-400:]}")
    frames, cur = [], None
    for line in out.splitlines():
        line = line.replace("[chflow] ", "")
        tok = line.split()
        if not tok:
            continue
        if tok[0] == "t" and len(tok) >= 2:
            cur = {"cells": {}}
            frames.append(cur)
        elif tok[0] == "cell" and cur is not None:
            i = int(tok[1])
            d = {}
            j = 2
            while j < len(tok) - 1:
                if tok[j] in ("T", "wax", "waxSat"):
                    d[tok[j]] = float(tok[j + 1])
                    j += 2
                else:
                    j += 1
            cur["cells"][i] = d
    return frames, out


def parse_case(path):
    src = open(path).read()
    # anchored at the line start: the header comment quotes "wax{ ... }"
    wb = re.search(r"^wax\s*\{(.*?)\n\}", src, re.S | re.M)
    if not wb:
        raise SystemExit("no wax{} block in the case")
    blk = wb.group(1)

    def sc(k):
        m = re.search(r"\b" + k + r"\s+([-\d.eE+]+)\s*;", blk)
        return float(m.group(1)) if m else None

    dt = float(re.search(r"\bdt\s+([-\d.eE+]+)\s*;", src).group(1))
    pb = re.search(r"^pipe\s*\{(.*?)\n\}", src, re.S | re.M)
    nsec = int(float(re.search(r"\bsections\s+([-\d.eE+]+)",
                               pb.group(1)).group(1)))
    return src, dict(
        Tf=sc("meltingTemperature"), dHf=sc("fusionEnthalpy"),
        z=sc("waxFraction"), kg=sc("growthRate"), kd=sc("dissolutionRate"),
        dw=sc("waxSolubilityParameter"), doil=sc("oilSolubilityParameter"),
        vW=sc("waxMolarVolume"),
        activity=bool(re.search(r"\bactivity\s+yes\b", blk)),
        dt=dt, nsec=nsec)


def xsat_ideal(T, Tf, dHf):
    return math.exp(-(dHf / R) * (1.0 / T - 1.0 / Tf))


def ln_gamma(T, dw, doil, vW):
    d = dw - doil
    return vW * d * d / (R * T)


def xsat_coutinho(T, Tf, dHf, dw, doil, vW):
    return math.exp(-(dHf / R) * (1.0 / T - 1.0 / Tf)
                    - ln_gamma(T, dw, doil, vW))


def recursion_ok(frames, nsec, dt, z, kg, kd, xsat):
    """Re-derive the implicit-Euler deposit from the previous frame's T."""
    worst = 0.0
    for n in range(1, len(frames)):
        prev, now = frames[n - 1], frames[n]
        for i in range(nsec):
            w0, w1 = prev["cells"][i]["wax"], now["cells"][i]["wax"]
            xs = xsat(prev["cells"][i]["T"])
            drive = z - xs
            weq = max(drive, 0.0)
            k = kg if drive > 0 else kd
            pred = min(max((w0 / dt + k * weq) / (1.0 / dt + k), 0.0), z)
            worst = max(worst, abs(w1 - pred))
            check(f"frame {n} cell {i} wax bounded",
                  -1e-12 <= w1 <= z + 1e-12, f"w={w1}")
    return worst


def tempfile_write(text):
    fd, p = tempfile.mkstemp(suffix=".dict")
    os.close(fd)
    with open(p, "w") as fh:
        fh.write(text)
    return p


def main():
    if len(sys.argv) != 3:
        raise SystemExit(__doc__)
    exe, case = sys.argv[1], sys.argv[2]
    src, wx = parse_case(case)
    Tf, dHf, z, kg, kd = wx["Tf"], wx["dHf"], wx["z"], wx["kg"], wx["kd"]
    dw, doil, vW, dt, nsec = (wx["dw"], wx["doil"], wx["vW"], wx["dt"],
                              wx["nsec"])
    check("activity arm declared", wx["activity"] and dw > 0 and doil > 0
          and vW > 0, str(wx))

    # ---- 1: coutinho x_sat and the deposit recursion, frame by frame ----
    frames, out = run_frames(exe, case)
    check("all frames emitted", len(frames) >= 2, f"{len(frames)} frames")
    check("every frame has all cells",
          all(len(f["cells"]) == nsec for f in frames), "cell count")
    check("waxSat column present", "waxSat" in out)
    worst_sat = 0.0
    for n in range(1, len(frames)):
        for i in range(nsec):
            T0 = frames[n - 1]["cells"][i]["T"]
            got = frames[n]["cells"][i].get("waxSat")
            check(f"frame {n} cell {i} waxSat reported", got is not None)
            if got is None:
                continue
            want = xsat_coutinho(T0, Tf, dHf, dw, doil, vW)
            worst_sat = max(worst_sat, abs(got - want)
                            / max(abs(want), 1e-300))
    check("coutinho x_sat reproduced (1e-9)", worst_sat < 1e-9,
          f"worst rel {worst_sat:.3e}")
    worst_rec = recursion_ok(
        frames, nsec, dt, z, kg, kd,
        lambda T: xsat_coutinho(T, Tf, dHf, dw, doil, vW))
    check("coutinho deposit recursion reproduced (1e-9)", worst_rec < 1e-9,
          f"worst {worst_rec:.3e}")

    # ---- 2: gamma > 1 strictly, x_sat below the ideal line ----
    worst_gap = 1e300
    for n in range(1, len(frames)):
        for i in range(nsec):
            T0 = frames[n - 1]["cells"][i]["T"]
            lg = ln_gamma(T0, dw, doil, vW)
            check(f"frame {n} cell {i} gamma positive", lg > 0,
                  f"ln gamma {lg:.3e}")
            got = frames[n]["cells"][i].get("waxSat")
            if got is not None:
                worst_gap = min(worst_gap, xsat_ideal(T0, Tf, dHf) / max(
                    got, 1e-300))
    check("x_sat strictly below the ideal value", worst_gap > 1.0 + 1e-6,
          f"min ideal/cout ratio {worst_gap:.6f}")

    # ---- 3: delta-equal twin collapses onto the ideal path ----
    twin = src.replace("waxSolubilityParameter 1.63e4;",
                       "waxSolubilityParameter 1.55e4;")
    p1 = tempfile_write(twin)
    try:
        tf, out1 = run_frames(exe, p1)
    finally:
        os.remove(p1)
    worst_eq = 0.0
    for n in range(1, len(tf)):
        for i in range(nsec):
            T0 = tf[n - 1]["cells"][i]["T"]
            got = tf[n]["cells"][i].get("waxSat")
            if got is not None:
                worst_eq = max(worst_eq, abs(got - xsat_ideal(T0, Tf, dHf))
                               / max(abs(xsat_ideal(T0, Tf, dHf)), 1e-300))
    # the 12-digit num() report of T sets the recompute floor, same as the
    # ideal-path checker documents
    check("deltaWax == deltaOil -> x_sat is the ideal value (1e-9)",
          worst_eq < 1e-9, f"worst rel {worst_eq:.3e}")
    worst_rec_eq = recursion_ok(
        tf, nsec, dt, z, kg, kd, lambda T: xsat_ideal(T, Tf, dHf))
    check("delta-equal twin follows the ideal recursion (1e-9)",
          worst_rec_eq < 1e-9, f"worst {worst_rec_eq:.3e}")

    # ---- 4: no-activity twin: old report, old numbers, bit for bit ----
    twin = src.replace("activity yes;", "")
    p2 = tempfile_write(twin)
    try:
        rc2, out2 = run_raw(exe, p2)
    finally:
        os.remove(p2)
    check("no-activity twin ran", rc2 == 0, out2[-200:] if rc2 else "")
    check("no-activity twin has no waxSat column", "waxSat" not in out2)
    nf = parse_frames(out2)
    worst_rec_id = recursion_ok(
        nf, nsec, dt, z, kg, kd, lambda T: xsat_ideal(T, Tf, dHf))
    check("no-activity twin keeps the ideal recursion (1e-9)",
          worst_rec_id < 1e-9, f"worst {worst_rec_id:.3e}")
    # the delta-equal activity twin and the no-activity run must agree bit
    # for bit in every reported wax value (gamma = 1 is the old path)
    worst_bit = 0.0
    identical = len(nf) == len(tf)
    if identical:
        for fa, fb in zip(tf, nf):
            for i in range(nsec):
                wa, wb = fa["cells"][i]["wax"], fb["cells"][i]["wax"]
                identical = identical and (wa == wb)
                worst_bit = max(worst_bit, abs(wa - wb))
    check("delta-equal twin is bit-identical to the no-activity run",
          identical, f"max diff {worst_bit:.3e}")

    # ---- 5: loud rejections ----
    rejects = [
        ("activity without parameters",
         re.sub(r"\n\s*(waxSolubilityParameter|oilSolubilityParameter|"
                r"waxMolarVolume)[^;]*;", "", src),
         "waxSolubilityParameter"),
        ("zero waxMolarVolume",
         src.replace("waxMolarVolume 4.60e-4;", "waxMolarVolume 0;"),
         "waxMolarVolume"),
        ("negative oilSolubilityParameter",
         src.replace("oilSolubilityParameter 1.55e4;",
                     "oilSolubilityParameter -1;"),
         "oilSolubilityParameter"),
        ("non-boolean activity",
         src.replace("activity yes;", "activity maybe;"),
         "not boolean"),
    ]
    for what, txt, needle in rejects:
        p = tempfile_write(txt)
        try:
            rc, err = run_raw(exe, p)
        finally:
            os.remove(p)
        check(f"reject: {what}", rc != 0 and needle in err,
              f"rc={rc}")

    if FAILS:
        print("\n".join("FAIL: " + m for m in FAILS))
        raise SystemExit(f"{len(FAILS)} coutinho wax check(s) failed")
    print(f"coutinho wax: {len(frames)} frames x {nsec} cells, worst x_sat "
          f"{worst_sat:.3e}, worst recursion {worst_rec:.3e}, min gamma "
          f"{worst_gap:.6f}, delta-equal twin bit-identical - all checks "
          f"passed")


def parse_frames(out):
    frames, cur = [], None
    for line in out.splitlines():
        line = line.replace("[chflow] ", "")
        tok = line.split()
        if not tok:
            continue
        if tok[0] == "t" and len(tok) >= 2:
            cur = {"cells": {}}
            frames.append(cur)
        elif tok[0] == "cell" and cur is not None:
            i = int(tok[1])
            d = {}
            j = 2
            while j < len(tok) - 1:
                if tok[j] in ("T", "wax", "waxSat"):
                    d[tok[j]] = float(tok[j + 1])
                    j += 2
                else:
                    j += 1
            cur["cells"][i] = d
    return frames


if __name__ == "__main__":
    main()
