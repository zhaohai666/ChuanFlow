#!/usr/bin/env python3
"""5.475 (G2): OLGA Global group honest single-phase subset on the transient network.

The incompressible lumped network carries one mass account: the booked liquid
inventory sum_free (vL + vH) times the constant density. The app prints one
`globalOut` line per frame -- a distinct first word, every pre-existing line
byte-identical:
    RMLGT      = rho * sum_free (vL + vH)
    RMTOT0     = rho * initial sum_free (vL + vH)
    RMDEL      = (RMLGT - RMTOT0) / RMTOT0
    ABSMASSERR = |RMLGT - RMTOT0 - cumulative net boundary mass inflow|
    RELMASSERR = ABSMASSERR / RMTOT0
    NINTGR     = committed time steps
    VOLGBL     = max |step volume-balance residual| / total free volume
    HT         = last committed time step
The checker re-derives RMLGT from the frame's own volumeOut lines, closes the
inventory decay against the blowdown physics, and pins the step ledger.

usage: check_kernel_global_out.py <chflow-1d-transient> <case.dict>
"""
import subprocess
import sys

if len(sys.argv) != 3:
    raise SystemExit(__doc__)

TRANSIENT, CASE = sys.argv[1:3]
checks = []


def check(name, ok, note=""):
    checks.append((name, bool(ok), note))


def toks_of(line):
    return line.replace("[chflow]", "").split()


def kv_from(toks, start=0):
    d = {}
    for i in range(start, len(toks) - 1, 2):
        try:
            d[toks[i]] = float(toks[i + 1])
        except ValueError:
            pass
    return d


def run(exe, path):
    return subprocess.run([exe, path], capture_output=True, text=True)


def near(a, b, tol=1e-9):
    return abs(a - b) <= tol * max(1.0, abs(a), abs(b))


RHO = 850.0
proc = run(TRANSIENT, CASE)
check("transient case converges", proc.returncode == 0 and "transient solved" in proc.stdout,
      proc.stderr[-200:] + proc.stdout[-200:])

frames = []
cur = None
for raw in proc.stdout.splitlines():
    t = toks_of(raw)
    if not t:
        continue
    if t[0] == "t":
        cur = {"t": float(t[1]), "global": None, "vol": {}}
        frames.append(cur)
    elif t[0] == "globalOut" and cur is not None:
        cur["global"] = kv_from(t, 1)
    elif t[0] == "volumeOut" and cur is not None:
        cur["vol"][t[1]] = kv_from(t, 2)

check("every frame carries exactly one globalOut line",
      len(frames) > 1 and all(f["global"] is not None for f in frames),
      f"{len(frames)} frames")
if all(f["global"] is not None for f in frames) and frames:
    check("globalOut has all 8 honest variables",
          all(k in frames[0]["global"] for k in
              ("RMLGT", "RMTOT0", "RMDEL", "ABSMASSERR",
               "RELMASSERR", "NINTGR", "VOLGBL", "HT")),
          f"{sorted(frames[0]['global'])}")
    m0 = frames[0]["global"]["RMLGT"]
    rmtot0 = frames[0]["global"]["RMTOT0"]
    check("RMTOT0 = initial RMLGT", near(rmtot0, m0))
    worst_rmlgt = 0.0
    worst_rmdel = 0.0
    for f in frames:
        g = f["global"]
        m = RHO * sum(v["volume"] * (v["hol"] + v["behyd"])
                      for v in f["vol"].values())
        worst_rmlgt = max(worst_rmlgt, abs(g["RMLGT"] - m) / max(1.0, abs(m)))
        if rmtot0 > 0:
            rmdel = (g["RMLGT"] - rmtot0) / rmtot0
            worst_rmdel = max(worst_rmdel, abs(g["RMDEL"] - rmdel))
        check("RMTOT0 constant", near(g["RMTOT0"], rmtot0, 0.0))
        check("RELMASSERR = ABSMASSERR / RMTOT0",
              rmtot0 > 0 and near(g["RELMASSERR"], g["ABSMASSERR"] / rmtot0, 1e-9))
        check("ABSMASSERR small", g["ABSMASSERR"] <= 1e-9 * max(1.0, rmtot0),
              f"{g['ABSMASSERR']}")
        check("RELMASSERR small", g["RELMASSERR"] <= 1e-9, f"{g['RELMASSERR']}")
        check("VOLGBL non-negative and tiny", 0.0 <= g["VOLGBL"] <= 1e-9,
              f"{g['VOLGBL']}")
    check("RMLGT equals rho * sum(VOLUME*(HOL+BEHYD)) from volumeOut",
          worst_rmlgt <= 1e-9, f"worst {worst_rmlgt}")
    check("RMDEL equals (RMLGT-RMTOT0)/RMTOT0", worst_rmdel <= 1e-9,
          f"worst {worst_rmdel}")
    # step ledger: first frame 0, each later frame +1, last step size dt
    steps = [int(f["global"]["NINTGR"]) for f in frames]
    check("NINTGR starts at 0 and increments by one per frame",
          steps[0] == 0 and all(b - a == 1 for a, b in zip(steps, steps[1:])),
          f"{steps[:4]}...{steps[-1]}")
    check("HT is 0 at t0 and dt on steady steps",
          frames[0]["global"]["HT"] == 0 and
          all(near(f["global"]["HT"], 0.05) for f in frames[1:]))
    # blowdown physics: the tank drains, so the inventory falls monotonically
    masses = [f["global"]["RMLGT"] for f in frames]
    check("tank drains: RMLGT decreases", masses[-1] < masses[0] and
          all(b <= a + 1e-9 for a, b in zip(masses, masses[1:])),
          f"{masses[0]} -> {masses[-1]}")
    check("RMDEL negative at the end (mass left the network)",
          frames[-1]["global"]["RMDEL"] < 0)

bad = [(n, note) for n, ok, note in checks if not ok]
for n, ok, note in checks:
    if not ok:
        print("FAIL", n, note)
print(f"globalOut: {sum(1 for _, ok, _ in checks if ok)}/{len(checks)} checks passed")
if bad:
    sys.exit(1)
