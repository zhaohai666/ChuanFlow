#!/usr/bin/env python3
"""5.714 (K3-3): app-level transient SIMPLE momentum arm sharing the unified
Crank-Nicolson theta split (`chflow-simple-foam`, `simple { dt ...; }`).

usage: check_simple_cn.py <binary> <base-case.dict>

Without `simple{ dt }` the app stays steady and byte-for-byte unchanged, even
when `schemes{ ddt CrankNicolson; }` is present (no ddt diagonal is assembled).
With `dt`, one implicit momentum step from the seeded velocity is closed by the
SIMPLE pressure loop on the same history, so `cnTheta = 1` is the implicit
Euler system bit for bit, `cnTheta = 0.5` adds the explicit old-time spatial
operator, and theta interpolates the transient response monotonically.

Checks:
  * steady byte gate: absent dt with ddt=steady vs ddt=CrankNicolson;
  * dt + Euler vs dt + CrankNicolson(cnTheta=1): VTU byte-identical and every
    solver line identical (only the declarative header differs);
  * dt + CrankNicolson(cnTheta=0.5 / 0.75): converged, VTU differs from Euler,
    and Umax increases monotonically with theta (0.5 < 0.75 < 1);
  * refusals: cnTheta 0.4, ddt backward with dt, dt <= 0, dt with turbulence.
"""
import re
import subprocess
import sys
import tempfile
from pathlib import Path

if len(sys.argv) != 3:
    raise SystemExit(__doc__)
BINARY, BASE = Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve()
TD = Path(tempfile.mkdtemp(prefix="chflow-simple-cn-"))
NUM = r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?"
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


base = BASE.read_text()
assert "ddt       steady;" in base
assert "simple\n{\n    maxIterations 300;" in base


def make(tag, ddt, theta=None, dt=None, extra=""):
    t = base.replace("ddt       steady;", "ddt       " + ddt + ";")
    if theta is not None:
        t = t.replace("ddt       " + ddt + ";",
                      "ddt       " + ddt + ";\n    cnTheta   " + str(theta) + ";")
    if dt is not None:
        t = t.replace("simple\n{\n    maxIterations 300;",
                      "simple\n{\n    dt        " + str(dt) + ";\n    maxIterations 300;")
    if extra:
        t = t.rstrip() + "\n" + extra + "\n"
    path = TD / (tag + ".dict")
    path.write_text(t)
    return path


def run(tag, path):
    cwd = TD / tag
    cwd.mkdir(parents=True, exist_ok=True)
    r = subprocess.run([BINARY, str(path)], capture_output=True, text=True,
                       cwd=cwd, timeout=600)
    out = r.stdout + r.stderr
    return r.returncode, out, cwd


def umax(out):
    m = re.search(r"U max magnitude: (" + NUM + r")", out)
    return float(m.group(1)) if m else None


def solver_lines(out):
    return [l for l in out.splitlines()
            if "SIMPLE: transient one-step momentum" not in l]


cases = {
    "steady": make("steady", "steady"),
    "steadyCn": make("steadyCn", "CrankNicolson", theta=0.5),
    "euler": make("euler", "Euler", dt=0.05),
    "cn1": make("cn1", "CrankNicolson", theta=1, dt=0.05),
    "cn075": make("cn075", "CrankNicolson", theta=0.75, dt=0.05),
    "cn05": make("cn05", "CrankNicolson", theta=0.5, dt=0.05),
    "badTheta": make("badTheta", "CrankNicolson", theta=0.4, dt=0.05),
    "badDdt": make("badDdt", "backward", dt=0.05),
    "badDt0": make("badDt0", "Euler", dt=0),
    "badDtNeg": make("badDtNeg", "Euler", dt=-0.05),
    "badTurb": make("badTurb", "CrankNicolson", theta=0.5, dt=0.05,
                    extra="turbulence { model kOmegaSST; intensity 0.05;"
                          " lengthScale 0.0056; relaxation 0.7; }"),
}
res = {tag: run(tag, path) for tag, path in cases.items()}

# A. steady byte gate
rc0, o0, c0 = res["steady"]
rc1, o1, c1 = res["steadyCn"]
ok("A: absent dt, ddt=CrankNicolson is stdout+VTU byte-identical to ddt=steady",
   rc0 == 0 and rc1 == 0 and o0 == o1
   and (c0 / "out.vtu").read_bytes() == (c1 / "out.vtu").read_bytes(),
   "rc=%d/%d" % (rc0, rc1))

# B. theta=1 is implicit Euler
rcE, oE, cE = res["euler"]
rc1t, o1t, c1t = res["cn1"]
ok("B: dt + CrankNicolson(cnTheta=1) converges and matches Euler byte-for-byte",
   rcE == 0 and rc1t == 0
   and solver_lines(oE) == solver_lines(o1t)
   and (cE / "out.vtu").read_bytes() == (c1t / "out.vtu").read_bytes(),
   "rc=%d/%d" % (rcE, rc1t))
ok("B: transient header names ddt and cnTheta",
   "SIMPLE: transient one-step momentum dt 0.05 ddt Euler cnTheta 0.5" in oE
   and "SIMPLE: transient one-step momentum dt 0.05 ddt CrankNicolson cnTheta 1" in o1t,
   o1t[:300])

# C. theta < 1 moves the trajectory monotonically
uE, u075, u05 = umax(oE), umax(res["cn075"][1]), umax(res["cn05"][1])
ok("C: cnTheta=0.5 and 0.75 converge and change the VTU from Euler",
   all(res[t][0] == 0 for t in ("cn075", "cn05"))
   and (cE / "out.vtu").read_bytes() != (res["cn075"][2] / "out.vtu").read_bytes()
   and (cE / "out.vtu").read_bytes() != (res["cn05"][2] / "out.vtu").read_bytes(),
   "Umax=%s/%s/%s" % (uE, u075, u05))
ok("C: Umax rises monotonically with theta (0.5 < 0.75 < 1)",
   uE is not None and u075 is not None and u05 is not None
   and u05 < u075 < uE,
   "Umax=%s/%s/%s" % (u05, u075, uE))

# D. refusals
for tag, needle in (("badTheta", "cnTheta '0.400000' is outside [0.5, 1.0]"),
                    ("badDdt", "requires schemes ddt"),
                    ("badDt0", "must be finite and positive"),
                    ("badDtNeg", "must be finite and positive"),
                    ("badTurb", "advances momentum by one step while")):
    rc, out, _ = res[tag]
    ok("D: %s is refused loudly" % tag, rc != 0 and needle in out, out[-240:])

print()
print("checks: %d, failures: %d" % (checks, len(fails)))
if fails:
    for f in fails:
        print("  FAILED:", f)
    raise SystemExit(1)
print("ALL GREEN")
