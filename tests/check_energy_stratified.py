#!/usr/bin/env python3
"""5.669 (P1-LOWMACH): stratified column under gravity, energy pRgh on/off.

Runs the same closed column twice:
  arm ON  - `energy { pRgh true; }` as shipped in the case;
  arm OFF - the same case with that one line removed (the historical path).

What is asserted (arm ON):
  * the solver reports converged and exits 0;
  * T is the exact linear conduction profile between the two isothermal walls
    (cell centres 290 + 20 (k + 1/2)/nz), to 1e-9;
  * the published head pHead equals the analytic hydrostatic deviation
    head(z) = beta |g| int_z^H (T - tRef) dz' at every cell (1e-8 of range),
    and pHead == p - p_rgh in the VTU;
  * the solved p_rgh is flat at round-off (<= 1e-12) and the column is at
    rest: VTU |U| <= 1e-12, log `U max magnitude` <= 1e-12, the printed
    deviatoric residual <= 1e-10, layers == nz, and the printed headRange
    matches the analytic range;
  * the closed energy balance is zero to the linear-solver tolerance.

What is asserted (arm OFF, historical path):
  * the run reports NOT converged and leaves a spurious circulation
    (log `U max magnitude` >= 1e-4, measured 9.0e-4) and a p field with real
    structure (spread >= 1e-3), and it publishes no pHead.

usage: check_energy_stratified.py <solver-binary> <case.dict>
"""
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile


def parse_case(text):
    def num(key):
        m = re.search(r"\b%s\s+([-+0-9.eE]+)\s*;" % key, text)
        if not m:
            raise SystemExit("case is missing %r" % key)
        return float(m.group(1))

    def vec(key):
        m = re.search(r"\b%s\s*\(([^)]+)\)\s*;" % key, text)
        if not m:
            raise SystemExit("case is missing %r" % key)
        return [float(x) for x in m.group(1).split()]

    mx = vec("max")
    cells = re.search(r"cells\s*\(([^)]+)\)", text)
    return {
        "beta": num("expansion"),
        "tRef": num("referenceT"),
        "gz": vec("gravity")[2],
        "H": mx[2],
        "nz": int(cells.group(1).split()[2]),
    }


def wall_temps(text):
    lo = re.search(r"T\s+([-+0-9.eE]+)\s*;", text)
    temps = [float(x) for x in re.findall(r"\bT\s+([-+0-9.eE]+)\s*;", text)]
    if len(temps) < 2:
        raise SystemExit("expected two wall temperatures in the case")
    return min(temps), max(temps)


def read_vtu(path):
    txt = open(path).read()
    out = {}
    for m in re.finditer(r'Name="([A-Za-z_0-9]+)"([^>]*)>(.*?)</DataArray>', txt, re.S):
        name, attrs, body = m.group(1), m.group(2), m.group(3)
        vals = [float(x) for x in body.split()]
        comps = re.search(r'NumberOfComponents="(\d+)"', attrs)
        ncomp = int(comps.group(1)) if comps else 1
        if ncomp == 1:
            out[name] = vals
        else:
            out[name] = [vals[i:i + ncomp] for i in range(0, len(vals), ncomp)]
    return out


def run(solver, workdir, text, name):
    d = os.path.join(workdir, name)
    os.makedirs(d, exist_ok=True)
    with open(os.path.join(d, "case.dict"), "w") as f:
        f.write(text)
    r = subprocess.run([solver, "case.dict"], cwd=d, capture_output=True,
                       text=True)
    return r, d


def main():
    solver, case = sys.argv[1], sys.argv[2]
    text = open(case).read()
    c = parse_case(text)
    tbot, ttop = wall_temps(text)
    work = tempfile.mkdtemp(prefix="chflow_strat_")
    failed = []

    def check(ok, msg):
        if not ok:
            failed.append(msg)

    # ------------------------------------------------------------ arm ON
    r, d = run(solver, work, text, "on")
    out = r.stdout
    check(r.returncode == 0, "arm ON exit code %d" % r.returncode)
    m_done = re.search(r"SIMPLE done: iterations=(\d+) continuity=(\S+) "
                       r"momentum=(\S+) \((converged|NOT converged)\)", out)
    check(bool(m_done), "arm ON: no SIMPLE summary")
    if m_done:
        check(m_done.group(4) == "converged",
              "arm ON: SIMPLE not converged (%s)" % m_done.group(0))
    m_u = re.search(r"U max magnitude: (\S+)", out)
    u_log = float(m_u.group(1)) if m_u else float("nan")
    check(u_log <= 1e-12, "arm ON: log U max %g > 1e-12" % u_log)
    m_pr = re.search(r"energy pRgh: layers (\d+) headRange (\S+) "
                     r"deviatoricMax (\S+)", out)
    check(bool(m_pr), "arm ON: no 'energy pRgh:' report")
    if m_pr:
        layers, head_range, dev_max = (int(m_pr.group(1)),
                                       float(m_pr.group(2)),
                                       float(m_pr.group(3)))
        check(layers == c["nz"], "layers %d != nz %d" % (layers, c["nz"]))
        check(dev_max <= 1e-10, "deviatoricMax %g > 1e-10" % dev_max)
    bal = re.search(r"energy: in (\S+) source (\S+) enthalpyOut (\S+) "
                    r"balance (\S+)", out)
    check(bool(bal), "arm ON: no energy balance line")
    if bal:
        check(abs(float(bal.group(4))) <= 1e-10,
              "energy balance %s not closed" % bal.group(4))

    v = read_vtu(os.path.join(d, "out_strat.vtu"))
    for fld in ("p", "p_rgh", "pHead", "T", "U"):
        check(fld in v, "VTU missing field %s" % fld)
    if all(f in v for f in ("p", "p_rgh", "pHead", "T", "U")):
        n = len(v["T"])
        H, nz, beta, gz, tref = (c["H"], c["nz"], c["beta"], c["gz"],
                                 c["tRef"])
        # linear conduction profile at cell centres
        terr = 0.0
        for tv in v["T"]:
            k = round((tv - tbot) / (ttop - tbot) * nz - 0.5)
            exact = tbot + (ttop - tbot) * (k + 0.5) / nz
            terr = max(terr, abs(tv - exact))
        check(terr <= 1e-9, "T not the linear conduction profile: err %g" % terr)
        # analytic head(z) = -int_z^H f_z dz' with f_z = -beta (T - tRef) gz
        # and T(z) = tbot + s z, s = (ttop - tbot)/H:
        # head(z) = beta gz [ (tbot - tref)(H - z) + s/2 (H^2 - z^2) ]
        def head_exact(z):
            s = (ttop - tbot) / H
            return beta * gz * ((tbot - tref) * (H - z)
                                + 0.5 * s * (H * H - z * z))

        zs = [H * (k + 0.5) / nz for k in range(nz)]
        # map each cell to its layer through T
        herr = 0.0
        prgh_max = 0.0
        phelm = 0.0
        hmin, hmax = 1e300, -1e300
        for i in range(n):
            k = int(round((v["T"][i] - tbot) / (ttop - tbot) * nz - 0.5))
            he = head_exact(zs[k])
            hmin = min(hmin, he)
            hmax = max(hmax, he)
            herr = max(herr, abs(v["pHead"][i] - he))
            prgh_max = max(prgh_max, abs(v["p_rgh"][i]))
            phelm = max(phelm, abs(v["p"][i] - (v["pHead"][i] + v["p_rgh"][i])))
        hrange = hmax - hmin
        check(herr <= 1e-8 * hrange,
              "pHead deviates from the analytic head: %g (range %g)"
              % (herr, hrange))
        check(abs(prgh_max) <= 1e-12, "p_rgh not flat: max %g" % prgh_max)
        check(phelm <= 1e-12, "p != pHead + p_rgh: %g" % phelm)
        if m_pr:
            check(abs(head_range - hrange) <= 1e-6 * hrange,
                  "printed headRange %g != analytic %g" % (head_range, hrange))
        umax = max(math.sqrt(sum(cu * cu for cu in u)) for u in v["U"])
        check(umax <= 1e-12, "arm ON: column not at rest, |U| max %g" % umax)

    # ------------------------------------------------------------ arm OFF
    twin = text.replace("    pRgh true;\n", "")
    # the historical arm stalls at |U| 9.0e-4 within the first 50 sweeps; 100
    # is enough to show the circulation without paying for 2000
    twin = re.sub(r"maxIterations\s+\d+\s*;", "maxIterations 100;", twin)
    check(twin != text, "could not remove the pRgh line from the case")
    r2, d2 = run(solver, work, twin, "off")
    out2 = r2.stdout
    m2 = re.search(r"SIMPLE done: iterations=(\d+) continuity=(\S+) "
                   r"momentum=(\S+) \((converged|NOT converged)\)", out2)
    check(bool(m2), "arm OFF: no SIMPLE summary")
    if m2:
        check(m2.group(4) == "NOT converged",
              "arm OFF: historical path unexpectedly converged")
    m_u2 = re.search(r"U max magnitude: (\S+)", out2)
    u2 = float(m_u2.group(1)) if m_u2 else 0.0
    check(u2 >= 1e-4, "arm OFF: expected spurious circulation, got %g" % u2)
    check("energy pRgh:" not in out2, "arm OFF: pRgh reported without pRgh")
    v2 = read_vtu(os.path.join(d2, "out_strat.vtu"))
    check("pHead" not in v2, "arm OFF: pHead published without pRgh")
    if "p" in v2:
        spread = max(v2["p"]) - min(v2["p"])
        check(spread >= 1e-3,
              "arm OFF: expected non-flat pressure, spread %g" % spread)

    shutil.rmtree(work, ignore_errors=True)
    if failed:
        for msg in failed:
            print("FAIL:", msg)
        raise SystemExit("energy stratified column verification FAILED")
    print("energy stratified column OK: ON converged in %s iters, |U| %.3e, "
          "p_rgh max %.3e, headRange %.6g, devMax %.3e; OFF %s"
          % (m_done.group(1) if m_done else "?",
             u_log, prgh_max, hrange, dev_max,
             "circulation %.3e" % u2))


if __name__ == "__main__":
    main()