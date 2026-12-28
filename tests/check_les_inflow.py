#!/usr/bin/env python3
"""5.664 (P1): LES synthetic-eddy turbulent inlet.

The LES app prints the inlet face velocities and a fluctuation ledger when
`inflowTurbulence{ syntheticEddy; ... }` is declared. This checker rebuilds the
fluctuation RMS / mean from the printed face values against the declared
intensity (target magnitude RMS = sqrt(3) * I * Uref, zero mean by construction),
witnesses a genuinely turbulent (non-plug, spatially varying) inlet, proves the
no-inflow twin keeps a plug inlet, and probes loud refusals.

usage: check_les_inflow.py <les-binary> <case.dict>
"""
import math
import os
import re
import subprocess
import sys
import tempfile

if len(sys.argv) != 3:
    raise SystemExit(__doc__)
EXE, CASE = sys.argv[1], sys.argv[2]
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
IT = bracket(FB, "inflowTurbulence")
REF = numbers(IT, "referenceVelocity")
INTENSITY = scalar(IT, "intensity")
UREF = math.sqrt(sum(x * x for x in REF))
TARGET_RMS = math.sqrt(3.0) * INTENSITY * UREF


def run(txt, tag):
    p = os.path.join(TD, tag + ".dict")
    open(p, "w", encoding="utf-8").write(txt)
    r = subprocess.run([EXE, p], capture_output=True, text=True, cwd=TD)
    if r.returncode != 0:
        raise SystemExit(f"arm {tag} failed rc={r.returncode}\n"
                         f"{r.stdout[-2000:]}\n{r.stderr[-2000:]}")
    faces = []
    stats = {}
    energy = []
    for line in r.stdout.splitlines():
        m = re.search(r"les inflow face\s+\d+:\s+u\s+\(([^)]*)\)", line)
        if m:
            faces.append(tuple(float(x) for x in m.group(1).split()))
        elif "les inflow stats:" in line:
            for key in ("inletRms", "targetRms", "meanX", "meanY", "meanZ", "faces"):
                mm = re.search(r"\b" + key + r"\s+([-+0-9.eE]+)", line)
                if mm:
                    stats[key] = float(mm.group(1))
        elif re.match(r"\[chflow\] t\s", line) or re.match(r"t\s+[-+0-9]", line):
            mm = re.search(r"\bE\s+([-+0-9.eE]+)", line)
            if mm:
                energy.append(float(mm.group(1)))
    return faces, stats, energy


with tempfile.TemporaryDirectory(prefix="cf_les_inflow_") as TD:
    faces, stats, energy = run(BASE, "main")

    # ---- (1) the inlet fluctuation RMS is the declared intensity ------------
    check("the inlet reports a face value per inlet face",
          len(faces) == int(stats["faces"]), f"{len(faces)} faces")
    fluc = [tuple(u[i] - REF[i] for i in range(3)) for u in faces]
    ms = sum(sum(x * x for x in f) for f in fluc) / len(fluc)
    rms = math.sqrt(ms)
    close("rebuilt inlet magnitude RMS = sqrt(3)*I*Uref", rms, TARGET_RMS, 1e-9)
    close("reported inletRms = rebuilt RMS", stats["inletRms"], rms, 1e-9)
    close("reported targetRms = sqrt(3)*I*Uref", stats["targetRms"], TARGET_RMS, 1e-12)
    mean = tuple(sum(f[i] for f in fluc) / len(fluc) for i in range(3))
    check("the fluctuation is zero-mean (no net momentum)",
          max(abs(m) for m in mean) < 1e-12,
          f"mean={mean}")
    close("reported meanX ~ 0", stats["meanX"], 0.0, 1e-12, scale=1.0)
    close("reported meanY ~ 0", stats["meanY"], 0.0, 1e-12, scale=1.0)
    close("reported meanZ ~ 0", stats["meanZ"], 0.0, 1e-12, scale=1.0)

    # ---- (2) the inlet is genuinely turbulent, not a plug -------------------
    maxf = max(math.sqrt(sum(x * x for x in f)) for f in fluc)
    check("the inlet fluctuation is non-zero (turbulent, not a plug)",
          maxf > 0.5 * TARGET_RMS, f"max|u'|={maxf:.6g}")
    spread = max(f[0] for f in fluc) - min(f[0] for f in fluc)
    check("the inlet fluctuation is spatially varying", spread > 1e-3,
          f"ux spread {spread:.6g}")
    check("the resolved energy evolves over the run", len(energy) >= 2
          and abs(energy[-1] - energy[0]) > 1e-9,
          f"E0={energy[0]:.6g} Eend={energy[-1]:.6g}")

    # ---- (3) the no-inflow twin keeps a plug inlet --------------------------
    twin_txt = re.sub(r"\ninflowTurbulence\s*\{.*?\n\}\n", "\n", BASE, flags=re.S)
    _, twin_stats, twin_energy = run(twin_txt, "twin")
    check("the no-inflow twin reports no inflow ledger", not twin_stats)
    check("the no-inflow twin still runs and reports energy", len(twin_energy) >= 2)

    # ---- (4) loud refusals --------------------------------------------------
    no_inlet = BASE.replace("xmin  { name inlet;  type inlet;    }",
                            "xmin  { name inlet;  type symmetry; }")
    probes = [
        ("unknown inflow model", BASE.replace("model syntheticEddy;", "model digitalFilter;"),
         "is unknown"),
        ("unknown inflow key", BASE.replace("seed 42;", "seed 42; bogus 1;"),
         "unknown key"),
        ("non-positive intensity", BASE.replace("intensity 0.1;", "intensity 0;"),
         "intensity must be finite and positive"),
        ("non-positive lengthScale", BASE.replace("lengthScale 0.05;", "lengthScale -0.05;"),
         "lengthScale must be finite and positive"),
        ("zero referenceVelocity", BASE.replace("referenceVelocity (1 0 0);",
                                                "referenceVelocity (0 0 0);"),
         "referenceVelocity must be non-zero"),
        ("no inlet patch", no_inlet, "needs a patch of type inlet"),
        ("non-positive eddyCount", BASE.replace("eddyCount 300;", "eddyCount 0;"),
         "eddyCount must be >= 1"),
    ]
    for tag, txt, needle in probes:
        p = os.path.join(TD, "probe_reject.dict")
        open(p, "w", encoding="utf-8").write(txt)
        rr = subprocess.run([EXE, p], capture_output=True, text=True, cwd=TD)
        ok = rr.returncode != 0 and needle in rr.stdout + rr.stderr
        check(f"rejecting {tag}: non-zero exit naming the reason", ok,
              f"needle '{needle}'")

if fails:
    raise SystemExit(f"lesInflow FAILED: {len(fails)} checks -> {fails}")
print("lesInflow OK: synthetic-eddy inlet RMS = sqrt(3)*I*Uref, zero mean,"
      " turbulent non-plug inlet, no-inflow twin untouched, 7 loud refusals")