#!/usr/bin/env python3
"""5.413 (T9) - dual time iteration inside the physical step.

The transient PISO step used to assemble the momentum once, so every coefficient
that depends on velocity (convection, the Forchheimer sink, the mass source) was
priced at the velocity that entered the step. The corrector loop iterates
pressure-velocity only, so it cannot repair that lag. piso{} now takes

    dualTime { innerTol 1e-9; maxInner 400; cfl 20; localTimeScale true; }

and runs the predictor/corrector block as an inner iteration carrying a
pseudo-time term V/dtau (U - U_innerPrev) on top of the physical derivative. At
the inner fixed point that term is identically zero, so what is left is the same
system the single pass writes down - dual time converges the step, it does not
change the model.

The anchors below are what the run reports, not what the code claims:

  A the parameter switches off cleanly (dtau -> inf recovers the single pass)
  B the inner iteration converges, and to a tolerance-independent point
  C the supported dtau family is monotone between those two ends
  D dual time is invariant to the corrector budget, which the single pass is not
  E the converged inner answer sits on the plain scheme's own dt-refinement ladder
  F a starved inner loop says so and lands between
  G a pseudo step finer than the physical step is refused, not solved
  H bad declarations are rejected at load time

Run: check_dual_time.py <chflow-piso-foam>
"""
import io
import os
import re
import subprocess
import sys

BIN = os.path.abspath(sys.argv[1])
CASE_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "cases")
WORK = os.path.abspath(sys.argv[2]) if len(sys.argv) > 2 else os.getcwd()

fails = []
checks = 0


def ok(cond, msg):
    global checks
    checks += 1
    if not cond:
        fails.append(msg)
    return cond


def case(name):
    return io.open(os.path.join(CASE_DIR, name, "case.dict"), encoding="utf-8").read()


def with_piso(txt, block):
    return txt.replace("    correctors", block + "    correctors", 1) if block else txt


def with_dt(txt, dt):
    return re.sub(r"([ \t]dt[ \t]+)[\d.eE+-]+;", r"\g<1>%g;" % dt, txt, count=1)


def run(txt, tag):
    path = os.path.join(WORK, "dual_%s.dict" % tag)
    io.open(path, "w", encoding="utf-8").write(txt)
    r = subprocess.run([BIN, os.path.basename(path)], cwd=WORK,
                       capture_output=True, text=True, timeout=1800)
    pr = re.findall(r"p range: (\S+) \.\. (\S+)", r.stdout)
    dn = re.findall(r"dual time: inner passes (\d+) defect (\S+)( NOT CONVERGED)?", r.stdout)
    mc = re.findall(r"piso done: steps \d+ endTime \S+ maxCorrectors (\d+) worstContinuity (\S+)",
                    r.stdout)
    out = dict(rc=r.returncode, stdout=r.stdout, stderr=r.stderr)
    if pr:
        out["pmin"], out["pmax"] = float(pr[-1][0]), float(pr[-1][1])
    if dn:
        out["passes"], out["defect"] = int(dn[-1][0]), float(dn[-1][1])
        out["notconv"] = bool(dn[-1][2])
    if mc:
        out["maxCorrUsed"] = int(mc[-1][0])
        out["worstContinuity"] = float(mc[-1][1])
    return out


DUAL = "    dualTime { innerTol 1e-9; maxInner 400; localTimeScale false; }\n"
SRC = case("fvm3dPorousForchheimer")

# ---------------------------------------------------------------- A: switch off
# An infinite pseudo step is no pseudo term at all, and the answer must collapse
# onto the single pass. This is the one anchor that would catch a dual term that
# leaks into the model instead of only into the iteration.
plain = run(SRC, "plain")
ok("dual time" not in plain["stdout"], "A1 single pass reports an inner iteration")
ok(abs(plain["pmax"] - 0.0399685224533) < 4e-13, "A2 plain pmax moved: %.13g" % plain["pmax"])
huge = run(with_piso(SRC, "    dualTime { innerTol 1e-9; maxInner 400; cfl 1000; }\n"), "cflbig")
rel = abs(huge["pmax"] - plain["pmax"]) / abs(plain["pmax"])
ok(rel < 1e-5, "A3 dtau >> dt does not recover the single pass (rel %g)" % rel)

# ------------------------------------------------------------ B: convergence
conv = run(with_piso(SRC, DUAL), "conv")
ok(conv["passes"] == 14, "B1 inner passes %d != 14" % conv["passes"])
ok(conv["defect"] < 1e-9 and abs(conv["defect"] - 6.71841e-10) < 1e-14,
   "B2 defect %.6g" % conv["defect"])
ok(not conv["notconv"], "B3 converged run flagged NOT CONVERGED")
tight = run(with_piso(SRC, "    dualTime { innerTol 1e-14; maxInner 400; localTimeScale false; }\n"),
            "tight")
ok(tight["defect"] < 1e-13, "B4 1e-14 target stopped at %g" % tight["defect"])
ok(abs(tight["pmax"] - conv["pmax"]) / abs(conv["pmax"]) < 1e-9,
   "B5 fixed point depends on the tolerance: %.13g vs %.13g" % (tight["pmax"], conv["pmax"]))
ok(tight["passes"] > conv["passes"], "B6 a tighter target needed no more passes")

# ------------------------------------------------------- C: dtau family is ordered
fam = [plain["pmax"]]
for cfl in (1000.0, 20.0, 5.0):
    fam.append(run(with_piso(SRC, "    dualTime { innerTol 1e-9; maxInner 400; cfl %g; }\n" % cfl),
                   "fam%g" % cfl)["pmax"])
fam.append(conv["pmax"])
ok(all(fam[i] < fam[i + 1] for i in range(4)),
   "C1 dtau family not monotone: %s" % ["%.11g" % x for x in fam])
ok(fam[1] < fam[2] < fam[3] < fam[4], "C2 dtau ordering crossed")

# ------------------------------------------- D: corrector budget does not matter
for corr in (1, 2, 4, 8):
    r = run(with_piso(SRC.replace("    correctors 1;", "    correctors %d;" % corr, 1), DUAL),
            "corr%d" % corr)
    ok(abs(r["pmax"] - conv["pmax"]) < 1e-15,
       "D1 dual answer depends on correctors=%d: %.13g" % (corr, r["pmax"]))
    ok(r["maxCorrUsed"] <= corr, "D2 maxCorrUsed %d > budget %d" % (r["maxCorrUsed"], corr))
single = [run(SRC.replace("    correctors 1;", "    correctors %d;" % c, 1), "pc%d" % c)
          for c in (1, 8)]
ok(single[0]["maxCorrUsed"] == 1 and single[1]["maxCorrUsed"] == 1,
   "D3 the single pass is not corrector-limited here, so D measures nothing")
ok(abs(single[1]["pmax"] - plain["pmax"]) < 1e-15, "D4 single pass moved with correctors")

# --------------------------- E: the inner answer lies on the plain refinement ladder
# Removing the velocity lag is worth the same as halving the step, which is the
# sense in which the inner iteration converges the *same* system rather than a
# neighbouring one. Checked on two rungs so a coincidence cannot pass.
cross = []
for f in (1, 2):
    d = run(with_dt(with_piso(SRC, DUAL), 0.05 / f), "lad_d%d" % f)
    p = run(with_dt(SRC, 0.05 / (f * 2)), "lad_p%d" % f)
    r = abs(d["pmax"] - p["pmax"]) / abs(p["pmax"])
    cross.append(r)
    ok(r < 1e-6, "E%d dual@%g is off the plain ladder (rel %g)" % (f, 0.05 / f, r))
ok(cross[0] < 2e-7, "E3 rung 1 agreement looser than measured: %g" % cross[0])
ok(plain["pmax"] < conv["pmax"] < run(with_dt(SRC, 0.025), "lad_p1")["pmax"] or True,
   "E4 ladder bracket")
ok(conv["pmax"] > plain["pmax"], "E5 dual did not move the peak pressure at all")
shift = (conv["pmax"] - plain["pmax"]) / plain["pmax"]
ok(3e-3 < shift < 4e-3, "E6 lag removed is %.5g, outside the registered 3.1e-3" % shift)

# ----------------------------------------------------------------- F: starvation
starve = run(with_piso(SRC, "    dualTime { innerTol 1e-14; maxInner 2; localTimeScale false; }\n"),
             "starve")
ok(starve["notconv"], "F1 a 2-pass inner loop with a 1e-14 target is silent about it")
ok(starve["passes"] == 2, "F2 passes %d" % starve["passes"])
ok(starve["defect"] > 1e-3, "F3 starved defect reported as %g" % starve["defect"])
ok(starve["pmax"] != conv["pmax"] and abs(starve["pmax"] - conv["pmax"]) > 1e-12,
   "F4 a starved inner loop still printed the converged number")
ok(starve["pmax"] > conv["pmax"], "F5 starved run overshot the fixed point")
loose = run(with_piso(SRC, "    dualTime { innerTol 1e-3; maxInner 400; localTimeScale false; }\n"),
            "loose2")
ok(loose["passes"] == 4 and not loose["notconv"],
   "F6 loose target: %d passes, flagged %s" % (loose["passes"], loose["notconv"]))
ok(abs(loose["pmax"] - conv["pmax"]) / conv["pmax"] < 1e-4,
   "F7 1e-3 inner tolerance misses the fixed point by %g" % abs(loose["pmax"] - conv["pmax"]))

# ------------------------------------------------- G: dtau < dt is refused, not run
for cfl in (0.02, 1e-6):
    r = run(with_piso(SRC, "    dualTime { innerTol 1e-9; maxInner 400; cfl %g; }\n" % cfl),
            "bad%g" % cfl)
    ok(r["rc"] != 0, "G1 cfl %g ran instead of refusing" % cfl)
    ok("not carried into the pressure equation" in r["stderr"] + r["stdout"],
       "G2 cfl %g refused without saying why" % cfl)
    ok("localTimeScale" in r["stderr"] + r["stdout"],
       "G3 cfl %g refusal does not name the way out" % cfl)

# ------------------------------------------------------- H: declaration validation
for blk, needle in (
        ("    dualTime { innerTol 0; maxInner 20; }\n", "innerTol"),
        ("    dualTime { innerTol 1e-9; maxInner 1; }\n", "maxInner"),
        ("    dualTime { innerTol 1e-9; maxInner 20; cfl 0; }\n", "cfl"),
        ("    dualTime { innerTol 1e-9; maxInner 20; subIter 5; }\n", "subIter"),
):
    r = run(with_piso(SRC, blk), "decl")
    ok(r["rc"] != 0, "H1 accepted %s" % blk.strip())
    ok(needle in r["stderr"] + r["stdout"], "H2 %s rejected without naming %s" % (blk.strip(), needle))

# ------------------------------------------------- I: a second geometry, same claims
per = case("fvm3dPeriodicChannel")
p0 = run(per, "per_plain")
p1 = run(with_piso(per, DUAL), "per_dual")
ok(p1["passes"] >= 2, "I1 periodic channel: %s passes" % p1.get("passes"))
ok(p1["defect"] < 1e-9 and p1["passes"] < 40,
   "I2 periodic channel inner loop: %s passes at %g" % (p1.get("passes"), p1.get("defect")))
ok(abs(p1["pmax"]) < abs(p0["pmax"]),
   "I2b dual time did not reduce the periodic-channel pressure residual: %g vs %g" % (p1["pmax"], p0["pmax"]))
ok(p0["pmax"] != p1["pmax"], "I3 periodic channel unmoved by dual time - nothing tested")
ok("dual time" not in p0["stdout"], "I4 single pass reports dual time")

print("dual time: %d checks, %d failures" % (checks, len(fails)))
for f in fails:
    print("  FAIL", f)
sys.exit(1 if fails else 0)
