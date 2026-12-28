#!/usr/bin/env python3
"""5.662 (P1): field-level thermal-NO post-processing on the combustion T field.

The combustion app solves a reacting slab with energy feedback (a per-cell T
field). An opt-in `nox{}` post-pass integrates the quasi-steady extended
Zeldovich kernel -- the SAME analytic formula as the chflow-3d-nox point app --
cell by cell over that solved T field, with a declared radical pool and residence
time. NO is a post-pass on T, not a coupled species.

This checker re-derives every cell's NO from the printed T and the declared pool
with an independent math.exp, rebuilds NOMax/NOMean/NOIntegral from the mesh,
cross-checks the hottest cell against the point kernel, proves the nox-free twin
is bit-identical on the combustion lines, and probes five loud refusals.

usage: check_combustion_nox.py <combustion-binary> <case.dict> <nox-binary>
"""
import math
import os
import re
import subprocess
import sys
import tempfile

if len(sys.argv) != 4:
    raise SystemExit(__doc__)
EXE, CASE, NOX_EXE = sys.argv[1], sys.argv[2], sys.argv[3]
BASE = open(CASE, encoding="utf-8").read()

fails = []


def check(what, ok, detail=""):
    print(f"{'ok:  ' if ok else 'FAIL:'} {what}" + (f" ({detail})" if detail else ""))
    if not ok:
        fails.append(what)


def close(what, got, want, tol, scale=None):
    s = abs(want) if scale is None else scale
    ok = abs(got - want) <= tol * max(s, 1e-30)
    check(what, ok, f"got={got:.12g} want={want:.12g} tol={tol:.3g}")
    return ok


def body(txt):
    return "\n".join(line.split("//")[0] for line in txt.splitlines())


def scalar(txt, key, default=0.0):
    m = re.search(r"\b" + re.escape(key) + r"\s+([-+0-9.eE]+)\s*;", txt)
    return float(m.group(1)) if m else default


def numbers(txt, key):
    m = re.search(r"\b" + re.escape(key) + r"\s*\(([^)]*)\)", txt)
    return [float(x) for x in m.group(1).split()] if m else []


def bracket(txt, key):
    m = re.search(r"\b" + re.escape(key) + r"\s*\{", txt)
    if not m:
        return ""
    start = m.end() - 1
    depth = 0
    for j in range(start, len(txt)):
        if txt[j] == "{":
            depth += 1
        elif txt[j] == "}":
            depth -= 1
            if depth == 0:
                return txt[start + 1:j]
    return ""


FB = body(BASE)
NOX = bracket(FB, "nox")
O = scalar(NOX, "O")
OH = scalar(NOX, "OH")
O2 = scalar(NOX, "O2")
N2 = scalar(NOX, "N2")
NO0 = scalar(NOX, "NO0", 0.0)
DT = scalar(NOX, "dt")
STEPS = scalar(NOX, "steps")
T_END = DT * STEPS
BLOCK = bracket(FB, "block")
LO, HI = numbers(BLOCK, "min"), numbers(BLOCK, "max")
CELLS = numbers(BLOCK, "cells")
NX = int(CELLS[0])
VOL = (HI[0] - LO[0]) / NX * (HI[1] - LO[1]) * (HI[2] - LO[2])


def no_final(T):
    """Independent extended Zeldovich, rebuilt from the published constants."""
    k1 = 1.8e11 * math.exp(-38370.0 / T)
    k2 = 1.8e10 * math.exp(-4685.0 / T)
    k3 = 7.1e10 * math.exp(-450.0 / T)
    lam = k2 * O2 + k3 * OH
    r1 = k1 * O * N2
    ns = r1 / lam
    return NO0 + 2.0 * r1 * T_END - ns * (1.0 - math.exp(-lam * T_END))


def run_combustion(txt, tag):
    p = os.path.join(TD, tag + ".dict")
    open(p, "w", encoding="utf-8").write(txt)
    r = subprocess.run([EXE, p], capture_output=True, text=True, cwd=TD)
    if r.returncode != 0:
        raise SystemExit(f"arm {tag} failed rc={r.returncode}\n"
                         f"{r.stdout[-2000:]}\n{r.stderr[-2000:]}")
    cells = {}
    summary = {}
    lines = {}
    for line in r.stdout.splitlines():
        m = re.search(r"combustion nox cell\s+(\d+):\s+T\s+([-+0-9.eE]+)\s+NO\s+([-+0-9.eE]+)", line)
        if m:
            cells[int(m.group(1))] = (float(m.group(2)), float(m.group(3)))
        elif "combustion nox:" in line:
            for key in ("NOMax", "NOMean", "TAtMax", "NOIntegral", "tEnd"):
                mm = re.search(r"\b" + key + r"\s+([-+0-9.eE]+)", line)
                if mm:
                    summary[key] = float(mm.group(1))
        for tagline in ("combustion summary:", "combustion flux:",
                        "combustion thermal:", "combustion balance:"):
            if tagline in line:
                lines[tagline] = line.strip()
    return cells, summary, lines


with tempfile.TemporaryDirectory(prefix="cf_combustion_nox_") as TD:
    cells, summ, lines = run_combustion(BASE, "main")

    # ---- (1) every cell's NO is the independent kernel on its T -----------
    check("the post-pass reports a NO value for every cell", len(cells) == NX,
          f"{len(cells)} of {NX}")
    worst = 0.0
    for c, (T, no) in cells.items():
        want = max(0.0, no_final(T))
        rel = abs(no - want) / max(abs(want), 1e-30)
        worst = max(worst, rel)
    check("every cell NO = independent Zeldovich on the printed T",
          worst < 1e-9, f"worst rel {worst:.3e}")

    # ---- (2) the ledger is rebuilt from the mesh --------------------------
    no_max = max(no for _, no in cells.values())
    no_int = sum(VOL * no for _, no in cells.values())
    no_mean = no_int / (NX * VOL)
    close("NOMax = max over the cell field", summ["NOMax"], no_max, 1e-9,
          scale=max(no_max, 1e-30))
    close("NOMean = volume-weighted mean", summ["NOMean"], no_mean, 1e-9,
          scale=max(no_mean, 1e-30))
    close("NOIntegral = sum V_c NO_c", summ["NOIntegral"], no_int, 1e-9,
          scale=max(no_int, 1e-30))
    close("tEnd = dt*steps", summ["tEnd"], T_END, 1e-12)
    check("the NO field is genuinely non-uniform (rides the T field)",
          no_max > 1.05 * min(no for _, no in cells.values()),
          f"max {no_max:.6g} min {min(no for _, no in cells.values()):.6g}")

    # ---- (3) cross-app: hottest cell == the point kernel ------------------
    t_at_max = summ["TAtMax"]
    nox_dict = (f"nox {{ T {t_at_max!r}; O {O!r}; OH {OH!r}; O2 {O2!r}; "
                f"N2 {N2!r}; NO0 {NO0!r}; dt {DT!r}; steps {int(STEPS)}; }}\n")
    p = os.path.join(TD, "point.dict")
    open(p, "w", encoding="utf-8").write(nox_dict)
    rr = subprocess.run([NOX_EXE, p], capture_output=True, text=True, cwd=TD)
    check("the point kernel runs at the hottest-cell temperature",
          rr.returncode == 0, rr.stderr[-300:])
    m = re.search(r"\bNOFinal\s+([-+0-9.eE]+)", rr.stdout)
    if m:
        close("combustion NOMax == chflow-3d-nox NOFinal at TAtMax",
              summ["NOMax"], float(m.group(1)), 1e-9, scale=max(no_max, 1e-30))

    # ---- (4) the nox-free twin is bit-identical on combustion lines -------
    twin_txt = re.sub(r"\nnox\s*\{.*?\n\}\n", "\n", BASE, flags=re.S)
    _, _, twin_lines = run_combustion(twin_txt, "twin")
    for tagline in ("combustion summary:", "combustion flux:",
                    "combustion thermal:", "combustion balance:"):
        check(f"nox-free twin bit-identical: {tagline}",
              lines.get(tagline) == twin_lines.get(tagline),
              f"\n  nox:  {lines.get(tagline)}\n  twin: {twin_lines.get(tagline)}")

    # ---- (5) loud refusals ------------------------------------------------
    no_thermal = re.sub(r"\n\s*thermal\s*\{.*?\n\s*\}\n", "\n", BASE, flags=re.S)
    probes = [
        ("nox without a solved temperature field", no_thermal,
         "needs the solved"),
        ("negative radical O", BASE.replace("O     1.0e-3;", "O     -1.0e-3;"),
         "finite and >= 0"),
        ("unknown nox key", BASE.replace("steps 100;", "steps 100; bogus 1;"),
         "unknown key"),
        ("degenerate radical pool", BASE.replace("O2    0.05;", "O2    0.0;")
                                        .replace("OH    1.0e-3;", "OH    0.0;"),
         "degenerate radical pool"),
        ("non-integer steps", BASE.replace("steps 100;", "steps 1.5;"),
         "positive integer"),
    ]
    for tag, txt, needle in probes:
        p = os.path.join(TD, "probe_reject.dict")
        open(p, "w", encoding="utf-8").write(txt)
        rr = subprocess.run([EXE, p], capture_output=True, text=True, cwd=TD)
        ok = rr.returncode != 0 and needle in rr.stdout + rr.stderr
        check(f"rejecting {tag}: non-zero exit naming the reason", ok,
              f"needle '{needle}'")

if fails:
    raise SystemExit(f"combustionNox FAILED: {len(fails)} checks -> {fails}")
print("combustionNox OK: per-cell Zeldovich on the solved T field, ledger rebuilt,"
      " hottest cell == point kernel, nox-free twin bit-identical, 5 loud refusals")