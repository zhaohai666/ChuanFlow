#!/usr/bin/env python3
"""§5.716 (P0-1): distributed scalar-property energy in chflow-3d-mpi-piso.

Independent checks (no C++ reference numbers):
  * np = 1 / 2 / 4 converge on the pure-conduction decay case and the heated
    started channel, and the gathered T / p / U columns agree to round-off;
  * the cosine decay mode is replayed from the discrete Neumann Laplacian
    eigenvalue lambda_d = 4 sin^2(m pi / 2N) / dx^2 and the implicit-Euler
    product (1 + dt alpha lambda_d)^(-nsteps), with the mean conserved;
  * the heated channel's inlet temperature and wall heat flux bound the field,
    and Boussinesq buoyancy measurably changes the transverse velocity;
  * unsupported energy arms (variable properties, variable-density buoyancy,
    pRgh, phaseChange, dissipation, unknown thermal BC) are refused loudly;
  * removing the energy{} block leaves the default 8-column dump and no
    energy log line (byte-identical default path).

usage: check_mpi_piso_energy.py <binary> <caseDecay> <caseChannel> <mpiexec> [--ledger PATH]
"""
import math
import os
import re
import statistics
import subprocess
import sys
import tempfile
from pathlib import Path

BINARY = Path(sys.argv[1]).resolve()
DECAY = Path(sys.argv[2]).resolve()
CHANNEL = Path(sys.argv[3]).resolve()
MPIEXEC = sys.argv[4]
LEDGER = Path(sys.argv[6]) if len(sys.argv) > 6 and sys.argv[5] == "--ledger" else None

checks = 0
fails = []


def check(cond, label):
    global checks
    checks += 1
    if not cond:
        fails.append(label)
        print("FAIL:", label)


def run(case_text, np, workdir, name):
    d = Path(workdir) / name
    d.mkdir(parents=True, exist_ok=True)
    case = d / "case.dict"
    case.write_text(case_text)
    r = subprocess.run([MPIEXEC, "-np", str(np), str(BINARY), str(case)],
                       cwd=d, capture_output=True, text=True, timeout=300)
    return r, d


def read_dump(d, np):
    p = d / ("flow_np%d.dat" % np)
    return [list(map(float, line.split())) for line in p.read_text().splitlines() if line.strip()]


def parse_energy_log(out):
    rows = re.findall(r"mpiPisoSolver energy t (\S+) Tmin (\S+) Tmax (\S+)", out)
    return [(float(t), float(lo), float(hi)) for t, lo, hi in rows]


def parse_dict(path):
    return path.read_text()


def main():
    decay_txt = parse_dict(DECAY)
    channel_txt = parse_dict(CHANNEL)
    with tempfile.TemporaryDirectory(prefix="cf_mpi_energy_") as td:
        results = {}
        for name, txt in (("decay", decay_txt), ("channel", channel_txt)):
            for np in (1, 2, 4):
                r, d = run(txt, np, td, "%s_np%d" % (name, np))
                check(r.returncode == 0,
                      "%s np=%d exit=%d %s" % (name, np, r.returncode, r.stderr[-300:]))
                check("converged 1 cgFail 0" in r.stdout,
                      "%s np=%d converged" % (name, np))
                rows = read_dump(d, np)
                check(len(rows) == (32 if name == "decay" else 128),
                      "%s np=%d row count %d" % (name, np, len(rows)))
                check(all(len(x) == 9 for x in rows),
                      "%s np=%d 9-column dump" % (name, np))
                elog = parse_energy_log(r.stdout)
                check(len(elog) >= 1, "%s np=%d energy log" % (name, np))
                results[(name, np)] = (rows, elog, r.stdout)

        # ---- np invariance ----
        ledger = []
        for name in ("decay", "channel"):
            base = results[(name, 1)][0]
            for np in (2, 4):
                cur = results[(name, np)][0]
                dT = max(abs(a[8] - b[8]) for a, b in zip(base, cur))
                dU = max(abs(a[5] - b[5]) + abs(a[6] - b[6]) + abs(a[7] - b[7])
                         for a, b in zip(base, cur))
                dP = max(abs(a[4] - b[4]) for a, b in zip(base, cur))
                check(dT < 2e-8, "%s np=%d T invariance %g" % (name, np, dT))
                check(dU < 2e-9, "%s np=%d U invariance %g" % (name, np, dU))
                check(dP < 2e-9, "%s np=%d p invariance %g" % (name, np, dP))
                ledger.append((name, np, dT, dU, dP))

        # ---- analytic cosine decay (independent replay) ----
        N = 32
        dx = 1.0 / N
        alpha = 0.5 / (1.0 * 1.0)
        dt, endTime = 0.005, 0.2
        nsteps = int(round(endTime / dt))
        lam_d = 4.0 * math.sin(math.pi / (2.0 * N)) ** 2 / dx ** 2
        amp_expected = 10.0 / (1.0 + dt * alpha * lam_d) ** nsteps
        amp_continuous = 10.0 * math.exp(-alpha * math.pi ** 2 * endTime)
        rows = results[("decay", 1)][0]
        xs = [r[1] for r in rows]
        Ts = [r[8] for r in rows]
        mean = statistics.mean(Ts)
        pred = [300.0 + amp_expected * math.cos(math.pi * x) for x in xs]
        max_err = max(abs(a - b) for a, b in zip(Ts, pred))
        check(abs(mean - 300.0) < 1e-9, "decay mean conserved %g" % mean)
        check(max_err < 1e-8, "decay discrete amplitude max error %g" % max_err)
        check(amp_expected > amp_continuous,
              "backward Euler decays slower than the exact exponential")
        elog = results[("decay", 1)][1]
        # cell-centre max of cos(pi (i+1/2)/N) is cos(pi/(2N)), not 1
        amp_max = amp_expected * math.cos(math.pi / (2.0 * N))
        check(abs(elog[-1][1] - (300.0 - amp_max)) < 2e-8
              and abs(elog[-1][2] - (300.0 + amp_max)) < 2e-8,
              "decay log extrema match analytic amplitude")

        # ---- heated channel + buoyancy feedback ----
        ch = results[("channel", 1)][0]
        Tmax = max(r[8] for r in ch)
        Tmin = min(r[8] for r in ch)
        check(Tmax > 350.0 and Tmin >= 299.999,
              "channel T range [%g, %g] respects inlet 350 and wall flux" % (Tmin, Tmax))
        no_buoy = channel_txt.replace("expansion 0.001;", "expansion 0;")
        check(no_buoy != channel_txt, "buoyancy variant substituted")
        r0, d0 = run(no_buoy, 1, td, "channel_nobuoy")
        check(r0.returncode == 0, "no-buoyancy twin exit=%d" % r0.returncode)
        ch0 = read_dump(d0, 1)
        du_buoy = max(abs(a[6] - b[6]) for a, b in zip(ch, ch0))
        check(du_buoy > 1e-6, "Boussinesq buoyancy changes Uy by %g" % du_buoy)

        # ---- default path byte-identical (no energy block) ----
        no_energy = re.sub(r"energy\s*\{[^}]*\}", "", decay_txt, count=1)
        r1, d1 = run(no_energy, 1, td, "decay_noenergy")
        check(r1.returncode == 0, "default no-energy twin exit=%d" % r1.returncode)
        rows1 = read_dump(d1, 1)
        check(all(len(x) == 8 for x in rows1), "no-energy dump keeps 8 columns")
        check("mpiPisoSolver energy" not in r1.stdout, "no-energy stdout has no energy line")

        # ---- refusals ----
        bad_variants = [
            ("variableProperties", "rho 1;", "variableProperties yes; rho 1;"),
            ("variableDensityBuoyancy", "rho 1;", "variableDensityBuoyancy yes; rho 1;"),
            ("pRgh", "rho 1;", "pRgh yes; rho 1;"),
            ("phaseChange", "rho 1;",
             "phaseChange { latentHeat 1e5; solidusT 290; liquidusT 295; mushyConstant 1e6; } rho 1;"),
            ("viscousDissipation", "rho 1;", "viscousDissipation yes; rho 1;"),
            ("turbulentDissipation", "rho 1;", "turbulentDissipation yes; rho 1;"),
            ("bad rho", "rho 1;", "rho 0;"),
            ("bad TType", "TType zeroGradient;", "TType weird;"),
        ]
        for label, old, new in bad_variants:
            src = channel_txt if label == "bad TType" else decay_txt
            txt = src.replace(old, new)
            check(txt != src, "refusal variant %s substituted" % label)
            r2, _ = run(txt, 1, td, "bad_" + re.sub(r"\W+", "_", label))
            check(r2.returncode != 0, "refusal %s exits nonzero" % label)
            out2 = r2.stdout + r2.stderr
            check("mpiPiso:" in out2 or "energy:" in out2,
                  "refusal %s names the gate" % label)

    if LEDGER:
        LEDGER.parent.mkdir(parents=True, exist_ok=True)
        LEDGER.write_text(
            "# §5.716 distributed energy: np invariance (T K, U m/s, p m2/s2)\n"
            "case\tnp\tdT_max\tdU_max\tdP_max\n"
            + "".join("%s\t%d\t%.6e\t%.6e\t%.6e\n" % row for row in ledger)
            + "# analytic decay: N=%d alpha=%g dt=%g steps=%d lambda_d=%.9g\n"
              "#   amp_discrete=%.12g amp_continuous=%.12g max_err=%.6e\n"
              % (N, alpha, dt, nsteps, lam_d, amp_expected, amp_continuous, max_err)
            + "# buoyancy: max |Uy_beta - Uy_0| = %.6e m/s\n" % du_buoy
        )

    print("checks %d failed %d" % (checks, len(fails)))
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main())
