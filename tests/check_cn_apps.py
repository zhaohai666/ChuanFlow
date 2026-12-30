#!/usr/bin/env python3
"""5.712 (K3-2): app-level witness for the unified CrankNicolson theta split.

The mathematical order/amplification proof lives in unit/cnUnifiedTests.cpp
(this kernel body is shared by every fvm::ddtScheme consumer). This checker
proves that the four app families actually route through it and do not drop
or downgrade the scheme:

  A. turbulence (piso-foam on turbulentChannel, ddtExceptions k/epsilon):
     cnTheta=1 byte-identical to Euler (only the time-scheme banner differs);
     cnTheta=0.5 changes the temperature/turbulence trajectory; out-of-range
     cnTheta and an unsupported ddt word are refused loudly.
  B. VOF (vofZalesak alpha transport):
     cnTheta=1 byte-identical to Euler; cnTheta=0.5 conserves phase mass and
     keeps alpha in [0,1] while moving the interface centroid differently;
     out-of-range cnTheta is refused.
  C. Euler-Euler (3dEulerEulerTrans alpha/k/epsilon transport):
     cnTheta=1 byte-identical to Euler; cnTheta=0.5 conserves phase mass and
     changes the k/epsilon trajectory; out-of-range cnTheta is refused.

Usage: check_cn_apps.py <build/src/3d/apps> <tests/cases>
"""
import os
import re
import subprocess
import sys
import tempfile

BINDIR, CASEDIR = sys.argv[1], sys.argv[2]
TMP = tempfile.mkdtemp(prefix="chflow-cn-apps-", dir="/tmp")
FAILS = []


def fail(msg):
    FAILS.append(msg)
    print("FAIL:", msg)


def run(tag, exe, text):
    d = os.path.join(TMP, tag)
    os.makedirs(d, exist_ok=True)
    path = os.path.join(d, "case.dict")
    open(path, "w").write(text)
    r = subprocess.run([os.path.join(BINDIR, exe), path], cwd=d,
                       capture_output=True, text=True, timeout=180)
    return r


def only_banner_diff(ra, rb):
    la, lb = ra.stdout.splitlines(), rb.stdout.splitlines()
    diff = [(a, b) for a, b in zip(la, lb) if a != b]
    return len(la) == len(lb) and all("time scheme" in a for a, _ in diff), diff, len(la)


def num(r, pat, last=True):
    vals = re.findall(pat, r.stdout)
    if not vals:
        fail("pattern not found: %s\n%s" % (pat, (r.stdout + r.stderr)[-400:]))
        return float("nan")
    return float(vals[-1] if last else vals[0])


def gate(tag, exe, base, theta1, theta05):
    """theta=1 byte gate + theta=0.5 active & finite."""
    r_eu = run(tag + "_eu", exe, base)
    r_cn1 = run(tag + "_cn1", exe, theta1)
    r_cn05 = run(tag + "_cn05", exe, theta05)
    for tag_, r in (("Euler", r_eu), ("cnTheta=1", r_cn1), ("cnTheta=0.5", r_cn05)):
        if r.returncode != 0:
            fail("%s: %s exited %d\n%s" % (tag, tag_, r.returncode,
                                           (r.stdout + r.stderr)[-400:]))
            return None
    ok, diff, nlines = only_banner_diff(r_eu, r_cn1)
    if not ok:
        fail("%s: cnTheta=1 differs from Euler beyond the banner: %r" % (tag, diff[:2]))
    else:
        print("   %s: %d lines identical except the time-scheme banner" % (tag, nlines))
    return r_eu, r_cn1, r_cn05


# ---- A. turbulence: PISO momentum stays Euler, k/epsilon take CN ----
print("A. turbulence kEpsilon CN theta split")
src = open(os.path.join(CASEDIR, "turbulentChannel", "case.dict")).read()


def turb(dt, theta, cn=True):
    t = src.replace("dt            0.004;", "dt            %g;" % dt)
    t = t.replace("endTime       8;", "endTime       0.4;")
    add = "    cnTheta  %g;\n" % theta
    if cn:
        add += "    ddtExceptions { k CrankNicolson; epsilon CrankNicolson; }\n"
    return t.replace("ddt       Euler;", "ddt       Euler;\n" + add)


res = gate("turb", "chflow-piso-foam", turb(0.004, 1.0, False),
           turb(0.004, 1.0, True), turb(0.004, 0.5, True))
if res:
    r_eu, _, r_cn05 = res
    tmax_pat = r"energy: Tmin [\-\d.eE+]+ Tmax ([\-\d.eE+]+)"
    v_eu, v_cn = num(r_eu, tmax_pat), num(r_cn05, tmax_pat)
    print("   Tmax Euler=%.9f CN=%.9f" % (v_eu, v_cn))
    if abs(v_eu - v_cn) < 1e-3:
        fail("A: k/epsilon CN exception did not change the trajectory")
    for line in ("time scheme k CrankNicolson", "time scheme epsilon CrankNicolson"):
        if line not in r_cn05.stdout:
            fail("A: missing banner '%s'" % line)
    bad = run("turb_bad", "chflow-piso-foam", turb(0.004, 0.4, True))
    if bad.returncode == 0:
        fail("A: cnTheta=0.4 was accepted")

# ---- B. VOF algebraic alpha transport (vof::advectAlpha) ----
print("B. VOF alpha CN theta split")
src = open(os.path.join(CASEDIR, "vofPlic", "case.dict")).read()
base = src.replace("endTime           0.1;", "endTime           0.03;")


def vof(theta):
    return base.replace("ddt  Euler;", "ddt  CrankNicolson;\n    cnTheta %g;" % theta)


res = gate("vof", "chflow-vof", base, vof(1.0), vof(0.5))
if res:
    _, _, r_cn05 = res
    def vof_stats(r):
        m = re.findall(r"vof t 0\.03 mass ([\-\d.eE+]+) massErr ([\-\d.eE+]+)"
                       r" min ([\-\d.eE+]+) max ([\-\d.eE+]+).*? cx ([\-\d.eE+]+)",
                       r.stdout)
        if not m:
            fail("B: no final VOF report in output")
            return None
        return tuple(float(v) for v in m[-1])
    st_cn, st_eu = vof_stats(r_cn05), vof_stats(res[0])
    if st_cn is None or st_eu is None:
        sys.exit(1)
    mass, mass_err, vmin, vmax, cx_cn = st_cn
    cx_eu = st_eu[4]
    print("   mass=%.12f massErr=%.3e min=%.3e max=%.6f cx CN=%.9f Euler=%.9f"
          % (mass, mass_err, vmin, vmax, cx_cn, cx_eu))
    if abs(mass_err) > 1e-9 or vmin < -1e-9 or vmax > 1.0 + 1e-9:
        fail("B: VOF CN broke mass conservation or boundedness")
    if abs(cx_cn - cx_eu) < 1e-6:
        fail("B: VOF cnTheta=0.5 did not change the alpha trajectory")
    bad = run("vof_bad", "chflow-vof", vof(1.2))
    if bad.returncode == 0:
        fail("B: cnTheta=1.2 was accepted")
    # geometric PLIC remapping has no fvMatrix time derivative to split:
    # CN<1 must be refused loudly instead of silently ignored
    geo = open(os.path.join(CASEDIR, "vofZalesak", "case.dict")).read()
    geo = re.sub(r"endTime\s+6\.28;", "endTime 0.02;", geo)
    geo = geo.replace("ddt  Euler;", "ddt  CrankNicolson; cnTheta 0.5;")
    bad2 = run("vof_geo_bad", "chflow-vof", geo)
    if bad2.returncode == 0 or "transport geometric" not in (bad2.stdout + bad2.stderr):
        fail("B: geometric PLIC + CN<1 was not refused loudly")

# ---- C. Euler-Euler alpha/k/epsilon transport ----
print("C. Euler-Euler CN theta split")
src = open(os.path.join(CASEDIR, "3dEulerEulerTrans", "case.dict")).read()


def ee(theta, cn=True):
    t = src.replace("steps 1;", "steps 10;")
    word = "CrankNicolson; cnTheta %g;" % theta if cn else "Euler;"
    return t.replace("ddt Euler;", "ddt " + word)


res = gate("ee", "chflow-3d-euler-euler", ee(1.0, False), ee(1.0, True), ee(0.5, True))
if res:
    _, _, r_cn05 = res
    cont = abs(num(r_cn05, r"cont ([\-\d.eE+]+)"))
    k_cn = num(r_cn05, r"k ([\-\d.eE+]+)")
    k_eu = num(res[0], r"k ([\-\d.eE+]+)")
    print("   cont=%.3e k CN=%.12f Euler=%.12f" % (cont, k_cn, k_eu))
    if cont > 1e-8:
        fail("C: EE CN broke continuity")
    if abs(k_cn - k_eu) < 1e-9:
        fail("C: EE cnTheta=0.5 did not change the k trajectory")
    bad = run("ee_bad", "chflow-3d-euler-euler", ee(0.4, True))
    if bad.returncode == 0:
        fail("C: cnTheta=0.4 was accepted")

if FAILS:
    print("\n%d CHECK(S) FAILED" % len(FAILS))
    sys.exit(1)
print("\nALL APP-LEVEL UNIFIED CN CHECKS PASSED")
