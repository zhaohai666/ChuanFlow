#!/usr/bin/env python3
"""5.559 (FWH): independent verification of the stationary-surface Ffowcs
Williams-Hawkings analogy in Farassat's Formulation 1A
(src/3d/apps/fwhApp.cpp, binary chflow-3d-fwh).

The app integrates the two surface terms on a declared sphere:

  4 pi p'(x,t) = d/dt  int_S [ rho0 v_n(tau) / r ] dS          (thickness)
               + (1/c) d/dt int_S [ l_r(tau) / r ] dS          (loading, far)
               +        int_S [ l_r(tau) / r^2 ] dS,           (loading, near)
  tau = t - r/c, l_r = p(tau) (n . rhat).

The checker never reuses the app's arithmetic. It places the exact surface
data of the exterior linear-acoustic spherical-wave solutions on the sphere
and compares the app's time series (DFT at the drive frequency) with the
closed-form field at exterior observers:

  * l = 0 monopole  p = A e^{ikr}/r             at R=2.5, 5, 20 (k a = 1);
  * l = 1 dipole    p = A h_1^(1)(kr) cos(theta) at theta = 0, 0.7, 1.2, pi/2,
    with the cos(theta) directivity and the pi/2 null;
  * panel refinement (12x24 -> 24x48 -> 48x96) lowers the error monotonically;
  * compact monopole (thickness arm alone, k a = 0.02): p = -i w rho a^2 V / R;
  * compact Curle dipole (loading arm alone, k a = 0.02):
    p = (a^2/3) P cos(theta) e^{ikR} (-i w/(cR) + 1/R^2);
  * two-arm superposition equals the sum of the two single-arm runs (1e-12);
  * the registered smoke deck runs with exactly zero pressure everywhere;
  * loud refusals for malformed / missing / conflicting declarations and for
    a retarded time that falls outside the surface table.

usage: check_fwh_acoustics.py <fwhExe> <caseDict>
"""
import cmath
import math
import os
import re
import subprocess
import sys
import tempfile

if len(sys.argv) != 3:
    raise SystemExit(__doc__)

EXE, CASE = sys.argv[1], os.path.abspath(sys.argv[2])
CASE_TEXT = open(CASE, encoding="utf-8").read()
TMP = tempfile.mkdtemp(prefix="chflow-fwh-")

fails = []
NCHECK = [0]


def check(name, cond, detail=""):
    NCHECK[0] += 1
    print(f"{'ok:  ' if cond else 'FAIL:'} {name} {detail}")
    if not cond:
        fails.append(name)


def run(text, tag):
    path = os.path.join(TMP, tag + ".dict")
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(text)
    r = subprocess.run([EXE, path], capture_output=True, text=True)
    return r.returncode, (r.stdout or "") + (r.stderr or "")


LINE = re.compile(r"FWH observer (\d+) t (\S+) p (\S+)")


def parse(blob):
    out = {}
    for line in blob.splitlines():
        m = LINE.search(line)
        if m:
            o = int(m.group(1))
            out.setdefault(o, []).append((float(m.group(2)), float(m.group(3))))
    for o in out:
        out[o].sort()
    return out


# --- exact exterior spherical-wave solutions (e^{-i w t} convention) --------
def h1_1(x):
    """Spherical Hankel function of the first kind, order 1."""
    j1 = math.sin(x) / (x * x) - math.cos(x) / x
    y1 = -math.cos(x) / (x * x) - math.sin(x) / x
    return complex(j1, y1)


def dh1_1(x):
    h0 = -1j * cmath.exp(1j * x) / x
    return h0 - 2.0 / x * h1_1(x)


C0 = 340.0
RHO = 1.225
A = 1.0

# Drive angular frequency and time grid: 2 periods of output, 200 samples per
# period, so a full period is an exact block of 200 samples for the DFT.
K = 1.0
W = K * C0
T = 2.0 * math.pi / W
DT = T / 200.0
NOUT = 401
TSTART = 0.0
TEND = TSTART + (NOUT - 1) * DT


def harmonic_amp(amp, omega, t):
    """Real signal whose complex (e^{-i w t}) amplitude is `amp`."""
    return amp.real * math.cos(omega * t) + amp.imag * math.sin(omega * t)


def fmt_list(xs):
    return " ".join(repr(float(x)) for x in xs)


def table_block(key, mode, amp, omega, tmin, tmax, extra=""):
    per = 2.0 * math.pi / omega
    n = max(9, int(math.ceil((tmax - tmin) / (per / 400.0))) + 1)
    ts = [tmin + (tmax - tmin) * i / (n - 1) for i in range(n)]
    vs = [harmonic_amp(amp, omega, t) for t in ts]
    return (f"    {key}\n    {{\n        angularMode {mode};{extra}\n"
            f"        time ( {fmt_list(ts)} );\n"
            f"        value ( {fmt_list(vs)} );\n    }}\n")


def deck(nt, nphi, c, rho0, tstart, tend, dt, positions, vel, prs,
         radius=A, header=""):
    """vel / prs: None or (mode, amp_complex, omega)."""
    pos = " ".join(repr(float(v)) for v in positions)
    text = header + "fwh\n{\n"
    text += f"    radius {radius!r};\n    nt {nt};\n    nphi {nphi};\n"
    text += f"    c {c!r};\n    rho0 {rho0!r};\n"
    text += f"    output {{ tStart {tstart!r}; tEnd {tend!r}; dt {dt!r}; }}\n"
    text += f"    observers {{ positions ( {pos} ); }}\n"
    # Every table spans the retarded-time range of all observers with margin.
    rmin = min(math.sqrt(positions[3 * i] ** 2 + positions[3 * i + 1] ** 2
                         + positions[3 * i + 2] ** 2)
               for i in range(len(positions) // 3))
    rmax = max(math.sqrt(positions[3 * i] ** 2 + positions[3 * i + 1] ** 2
                         + positions[3 * i + 2] ** 2)
               for i in range(len(positions) // 3))
    if vel is not None:
        m, amp, om = vel
        text += table_block("radialVelocity", m, amp, om,
                            tstart - (rmax + radius) / c - 5.0 * dt,
                            tend - (rmin - radius) / c + 5.0 * dt)
    if prs is not None:
        m, amp, om = prs
        text += table_block("pressure", m, amp, om,
                            tstart - (rmax + radius) / c - 5.0 * dt,
                            tend - (rmin - radius) / c + 5.0 * dt)
    text += "}\n"
    return text


def dft(out, o, omega, k0=40, n=200):
    """Complex amplitude (e^{-i w t}) of observer o over one exact period."""
    rows = out[o]
    dt = rows[1][0] - rows[0][0]
    s = 0j
    for j in range(n):
        t, p = rows[k0 + j]
        s += p * cmath.exp(1j * omega * t)
    return 2.0 * s * dt / (n * dt)


def pos_at(R, th):
    return [R * math.sin(th), 0.0, R * math.cos(th)]


def relerr(got, want):
    return abs(got - want) / abs(want)


# ===========================================================================
# T1: exact l = 0 monopole exterior field on the sphere (k a = 1)
# ===========================================================================
p_a = A * cmath.exp(1j * K * A) / A
u_a = (1.0 / (1j * W * RHO)) * A * cmath.exp(1j * K * A) * (1j * K / A - 1.0 / (A * A))
obs1 = [pos_at(2.5, 2.2), pos_at(5.0, 0.7), pos_at(20.0, 0.7)]
text = deck(48, 96, C0, RHO, TSTART, TEND, DT, [v for p in obs1 for v in p],
            (0, u_a, W), (0, p_a, W), header="// exact monopole\n")
rc, blob = run(text, "monopole")
out = parse(blob)
check("T1 monopole run succeeds", rc == 0, f"rc={rc}")
amps = {}
for i, pl in enumerate(obs1):
    R = math.sqrt(sum(v * v for v in pl))
    exact = A * cmath.exp(1j * K * R) / R
    got = dft(out, i, W)
    amps[i] = got
    e = relerr(got, exact)
    check(f"T1 monopole exact field R={R} {relerr.__name__}", e < 3e-3,
          f"rel={e:.3e} |got|={abs(got):.9g} |exact|={abs(exact):.9g}")
check("T1 monopole 1/r decay 20 vs 5",
      abs(abs(amps[2]) / abs(amps[1]) - 0.25) < 5e-4,
      f"ratio={abs(amps[2]) / abs(amps[1]):.9g}")

# ===========================================================================
# T2: exact l = 1 dipole exterior field (k a = 1), directivity and null
# ===========================================================================
p_a = A * h1_1(K * A)
u_a = (1.0 / (1j * W * RHO)) * A * K * dh1_1(K * A)
thetas = [0.0, 0.7, 1.2, math.pi / 2.0]
obs2 = [pos_at(5.0, th) for th in thetas]
text = deck(48, 96, C0, RHO, TSTART, TEND, DT, [v for p in obs2 for v in p],
            (1, u_a, W), (1, p_a, W), header="// exact dipole\n")
rc, blob = run(text, "dipole")
out = parse(blob)
check("T2 dipole run succeeds", rc == 0, f"rc={rc}")
dip = {}
for i, th in enumerate(thetas):
    exact = A * h1_1(K * 5.0) * math.cos(th)
    got = dft(out, i, W)
    dip[i] = got
    if abs(exact) > 1e-6:
        e = relerr(got, exact)
        check(f"T2 dipole exact field theta={th}", e < 3e-3,
              f"rel={e:.3e}")
check("T2 dipole null at theta=pi/2",
      abs(dip[3]) / abs(dip[0]) < 3e-3, f"ratio={abs(dip[3]) / abs(dip[0]):.3e}")
for i, th in enumerate(thetas[:-1]):
    if th == 0.0:
        continue
    check(f"T2 dipole directivity cos(theta) theta={th}",
          abs(abs(dip[i]) / abs(dip[0]) - math.cos(th)) < 2e-3,
          f"got={abs(dip[i]) / abs(dip[0]):.6f} want={math.cos(th):.6f}")

# ===========================================================================
# T3: panel refinement lowers the dipole quadrature error monotonically
# ===========================================================================
errs = []
for nt, nphi in ((12, 24), (24, 48), (48, 96)):
    text = deck(nt, nphi, C0, RHO, TSTART, TEND, DT, pos_at(5.0, 0.7),
                (1, u_a, W), (1, p_a, W))
    rc, blob = run(text, f"refine{nt}")
    out = parse(blob)
    exact = A * h1_1(K * 5.0) * math.cos(0.7)
    errs.append(relerr(dft(out, 0, W), exact))
check("T3 refinement monotone", errs[0] > errs[1] > errs[2],
      " ".join(f"{e:.3e}" for e in errs))
check("T3 refinement factor >= 2 on last step", errs[2] * 2.0 <= errs[1],
      f"{errs[1]:.3e} -> {errs[2]:.3e}")

# ===========================================================================
# T4: compact monopole -- thickness arm alone (k a = 0.02, kr = 100)
# ===========================================================================
KC = 0.02
WC = KC * C0
TC = 2.0 * math.pi / WC
DTC = TC / 200.0
NOUTC = 401
T4S = 0.0
T4E = T4S + (NOUTC - 1) * DTC
V = 0.01
R4 = 5000.0
th4 = 1.0
text = deck(24, 48, C0, RHO, T4S, T4E, DTC, pos_at(R4, th4),
            (0, complex(V), WC), None, header="// compact monopole\n")
rc, blob = run(text, "compactMono")
out = parse(blob)
got = dft(out, 0, WC)
want = -1j * WC * RHO * A * A * V * cmath.exp(1j * KC * R4) / R4
e = relerr(got, want)
check("T4 compact monopole thickness law", rc == 0 and e < 1e-3,
      f"rel={e:.3e} |got|={abs(got):.9g} |want|={abs(want):.9g}")

# ===========================================================================
# T5: compact Curle dipole -- loading arm alone (k a = 0.02, kr = 200)
# ===========================================================================
P5 = 1.0
R5 = 1.0e5
th5 = 0.6
text = deck(64, 128, C0, RHO, T4S, T4E, DTC, pos_at(R5, th5),
            None, (1, complex(P5), WC), header="// compact dipole\n")
rc, blob = run(text, "compactDip")
out = parse(blob)
got = dft(out, 0, WC)
want = (A * A / 3.0) * P5 * math.cos(th5) * cmath.exp(1j * KC * R5) * (
    -1j * WC / (C0 * R5) + 1.0 / (R5 * R5))
e = relerr(got, want)
check("T5 compact Curle dipole loading law", rc == 0 and e < 1e-3,
      f"rel={e:.3e} |got|={abs(got):.9g} |want|={abs(want):.9g}")

# ===========================================================================
# T6: linearity -- both arms together equal the sum of the single-arm runs
# ===========================================================================
p_m = A * cmath.exp(1j * K * A) / A
u_m = (1.0 / (1j * W * RHO)) * A * cmath.exp(1j * K * A) * (1j * K / A - 1.0 / (A * A))
p_d = A * h1_1(K * A)
u_d = (1.0 / (1j * W * RHO)) * A * K * dh1_1(K * A)
obs6 = pos_at(4.0, 0.9)
t_vel = deck(24, 48, C0, RHO, TSTART, TEND, DT, obs6, (0, u_m, W), None,
             header="// thickness only\n")
t_prs = deck(24, 48, C0, RHO, TSTART, TEND, DT, obs6, None, (1, p_d, W),
             header="// loading only\n")
t_both = deck(24, 48, C0, RHO, TSTART, TEND, DT, obs6, (0, u_m, W),
              (1, p_d, W), header="// both arms\n")
o_vel = parse(run(t_vel, "armVel")[1])
o_prs = parse(run(t_prs, "armPrs")[1])
rcb, blob_b = run(t_both, "armBoth")
o_both = parse(blob_b)
rows_v, rows_p, rows_b = o_vel[0], o_prs[0], o_both[0]
max_rel = 0.0
max_abs = 0.0
for (t, pv), (_, pp), (_, pb) in zip(rows_v, rows_p, rows_b):
    ref = max(abs(pv), abs(pp), 1e-30)
    max_rel = max(max_rel, abs(pb - (pv + pp)) / ref)
    max_abs = max(max_abs, abs(pb - (pv + pp)))
check("T6 two arms superpose exactly", rcb == 0 and max_rel < 1e-11,
      f"max_rel={max_rel:.3e} max_abs={max_abs:.3e}")

# ===========================================================================
# T7: registered smoke deck runs and is identically zero
# ===========================================================================
rc, blob = run(CASE_TEXT, "smoke")
out = parse(blob)
rows = out.get(0, [])
check("T7 smoke deck exits 0", rc == 0, f"rc={rc}")
check("T7 smoke deck sample count", len(rows) == 21, f"n={len(rows)}")
check("T7 smoke deck pressure identically zero",
      all(p == 0.0 for _, p in rows), f"max={max((abs(p) for _, p in rows), default=-1)}")

# ===========================================================================
# T8: loud refusals
# ===========================================================================
BASE = deck(16, 32, C0, RHO, TSTART, TEND, DT, pos_at(5.0, 0.7),
            (0, complex(0.01), W), (0, complex(0.01), W))


def refuse(name, text, needle):
    rc, blob = run(text, "refuse_" + re.sub(r"\W+", "_", name))
    ok = rc != 0 and needle in blob
    check("T8 refuse: " + name, ok, f"rc={rc}" if ok else f"rc={rc} blob={blob[-200:]!r}")


refuse("missing fwh block", "radius 1.0;\n", "needs an fwh{} declaration")
refuse("unknown fwh key", BASE.replace("    c 340.0;", "    c 340.0;\n    bogus 1;"),
       "unknown key 'bogus'")
refuse("non-positive radius", BASE.replace("radius 1.0;", "radius 0.0;"),
       "radius must be positive")
refuse("fractional nt", BASE.replace("nt 16;", "nt 16.5;"),
       "nt must be an integer")
refuse("too few nphi", BASE.replace("nphi 32;", "nphi 2;"),
       "nphi must be an integer")
refuse("non-positive c", BASE.replace("c 340.0;", "c -1.0;"),
       "c must be positive")
refuse("non-positive rho0", BASE.replace("rho0 1.225;", "rho0 0.0;"),
       "rho0 must be positive")
refuse("observer vector not multiple of 3",
       BASE.replace("positions ( ", "positions ( 1.0 ", 1), "multiple of 3")
refuse("observer inside sphere",
       deck(16, 32, C0, RHO, TSTART, TEND, DT, pos_at(0.5, 0.7),
            (0, complex(0.01), W), None),
       "lies inside the data sphere")
refuse("no surface data at all",
       deck(16, 32, C0, RHO, TSTART, TEND, DT, pos_at(5.0, 0.7), None, None),
       "needs radialVelocity and/or pressure")
refuse("time/value size mismatch",
       BASE.replace("angularMode 0;\n        time (", "angularMode 0;\n        time ( 9.0", 1),
       "different sizes")
refuse("non-monotone time table",
       re.sub(r"(time \( )([^ ]+) ([^ ]+)", r"\1\3 \2",
              deck(16, 32, C0, RHO, TSTART, TEND, DT, pos_at(5.0, 0.7),
                   (0, complex(0.0), W), None), count=1), "strictly increasing")
refuse("unknown angularMode",
       BASE.replace("angularMode 0;", "angularMode 2;", 1),
       "angularMode must be 0")
refuse("missing angularMode",
       BASE.replace("        angularMode 0;\n", "", 1), "missing angularMode")
refuse("non-positive output dt",
       BASE.replace(f"dt {DT!r};", "dt 0.0;"), "dt must be positive")
refuse("tEnd not above tStart",
       BASE.replace(f"tEnd {TEND!r};", f"tEnd {TSTART!r};"),
       "tEnd must exceed tStart")
refuse("unknown output key",
       BASE.replace(f"dt {DT!r};", f"dt {DT!r}; foo 1;"), "unknown key 'foo'")
refuse("unknown observers key",
       BASE.replace("observers { positions", "observers { count 1; positions"),
       "unknown key 'count'")
refuse("retarded time outside table",
       BASE.replace("positions ( ", "positions ( 900.0 0.0 0.0 ", 1),
       "outside the surface table")

print()
if fails:
    print(f"FAILED {len(fails)} of {NCHECK[0]}: {fails}")
    sys.exit(1)
print(f"all {NCHECK[0]} checks passed")