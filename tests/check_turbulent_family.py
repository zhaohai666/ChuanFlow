#!/usr/bin/env python3
"""Verify the 5.498 turbulence model family: Spalart-Allmaras, Wilcox standard
k-omega, Menter BSL k-omega, Langtry-Menter gamma-Re_theta transition and the
SST-based DDES / IDDES hybrids.

The script drives the steady SIMPLE solver on the shared wall-function plane
channel for kOmega, kOmegaBSL, kOmegaSST (reference), ddes, iddes and
gammaReTheta, on a 64-cell wall-resolved channel for spalartAllmaras and on a
coarse flat plate for gammaReTheta; it also runs a short PISO transient with
gammaReTheta to exercise the dt-dependent transport path.

Besides the usual wall-shear, profile, energy-balance and convergence checks,
the checker re-derives every new closure from the vtu cell fields:
  - kOmega / kOmegaBSL: nut = k/omega, the wall-cell log-layer pair, and the
    discrete k and omega transport residuals under their own coefficients
    (kOmega: alpha = 0.52, beta = 0.072, sigma = 0.5; BSL: Menter F1/F2
    blending, cross-diffusion, unlimited k production and omega source
    gamma_w |S|^2); the two models must also move Ub measurably, with
    kOmega < kOmegaBSL < kOmegaSST;
  - gammaReTheta: gamma in [0,1] with gamma ~ 1 at gammaInlet = 1, the
    Re_theta_t and gamma transport residuals under the Langtry-Menter
    correlation, and on the plate the growth of gamma from the low inlet
    value downstream plus the intensity dependence of Re_theta_t;
  - DDES / IDDES: the cell-wise blending lengths ddesLength / iddesLength
    re-derived from k, omega, nut and the strain, F_DES = l_RANS/l_hybrid in
    the k destruction residual, and the measurable IDDES shift of Ub;
  - Spalart-Allmaras: no k/omega fields written, nut = nuTilda*fv1(chi), the
    discrete nuTilda balance with wall Dirichlet zero and molecular wall
    diffusivity, the purely molecular wall shear implied by the momentum
    balance (U0 = force H dy / (4 nu)), symmetry and the heat balance;
  - configuration refusal of an unknown model name, gammaInlet outside [0,1]
    and C_DES <= 0.
"""
import math
import os
import re
import shutil
import subprocess
import sys

KAPPA = 0.41
BETA_STAR = 0.09
A1 = 0.31
SIGMA_K1 = 0.85
SIGMA_K2 = 1.0
SIGMA_W1 = 0.5
SIGMA_W2 = 0.856
BETA1 = 0.075
BETA2 = 0.0828
GAMMA1 = BETA1 / BETA_STAR - SIGMA_W1 * KAPPA * KAPPA / math.sqrt(BETA_STAR)
GAMMA2 = BETA2 / BETA_STAR - SIGMA_W2 * KAPPA * KAPPA / math.sqrt(BETA_STAR)
ALPHA_KO = 0.52
BETA_KO = 0.072
SIGMA_KO = 0.5
CA1, CA2 = 2.0, 0.06
CE1, CE2 = 1.0, 50.0
C_THETAT, SIGMA_THETAT = 0.03, 2.0
CR_SEP = 3.235
VNN = 2.193
# Spalart-Allmaras constants (positive form)
CB1, SIGMA_SA, CB2 = 0.1355, 2.0 / 3.0, 0.622
CV1, CW2, CW3 = 7.1, 0.3, 2.0
CT3, CT4, R_LIMIT = 1.2, 0.5, 10.0
CW1 = CB1 / (KAPPA * KAPPA) + (1.0 + CB2) / SIGMA_SA


class Checks(object):
    def __init__(self):
        self.total = 0
        self.failed = 0

    def check(self, cond, label):
        self.total += 1
        if cond:
            print("ok:   %s" % label)
        else:
            self.failed += 1
            print("FAIL: %s" % label)


# ---------------------------------------------------------------- vtu parser
def parse_vtu(path):
    txt = open(path).read()
    pts = [float(v) for v in re.search(
        r'<DataArray type="Float64" NumberOfComponents="3" format="ascii">'
        r'\s*(.*?)</DataArray>', txt, re.S).group(1).split()]
    points = list(zip(pts[0::3], pts[1::3], pts[2::3]))
    conn = [int(v) for v in re.search(
        r'Name="connectivity" format="ascii">\s*(.*?)</DataArray>', txt,
        re.S).group(1).split()]
    offs = [int(v) for v in re.search(
        r'Name="offsets" format="ascii">\s*(.*?)</DataArray>', txt, re.S
    ).group(1).split()]
    cents = []
    prev = 0
    for o in offs:
        vs = conn[prev:o]
        prev = o
        cents.append(tuple(sum(points[v][k] for v in vs) / len(vs)
                           for k in range(3)))
    u_m = re.search(
        r'<DataArray[^>]*Name="U" NumberOfComponents="3"[^>]*format="ascii">'
        r'\s*(.*?)</DataArray>', txt, re.S)
    uv = [float(v) for v in u_m.group(1).split()]
    out = {
        "names": set(),
        "x": [c[0] for c in cents],
        "y": [c[1] for c in cents],
        "z": [c[2] for c in cents],
        "Ux": [uv[i] for i in range(0, len(uv), 3)],
        "Uy": [uv[i] for i in range(1, len(uv), 3)],
        "Uz": [uv[i] for i in range(2, len(uv), 3)],
    }
    for m in re.finditer(
            r'<DataArray[^>]*Name="([A-Za-z_][A-Za-z0-9_]*)"[^>]*'
            r'format="ascii">\s*(.*?)</DataArray>', txt, re.S):
        name, body = m.group(1), m.group(2)
        if name in ("U", "connectivity", "offsets", "faces", "types"):
            continue
        out[name] = [float(v) for v in body.split()]
        out["names"].add(name)
    return out


def sorted_column(f, height):
    order = sorted(range(len(f["y"])), key=lambda i: f["y"][i])
    g = {"names": f["names"]}
    for key in f:
        if key == "names":
            continue
        g[key] = [f[key][i] for i in order]
    g["yw"] = [min(v, height - v) for v in g["y"]]
    return g


def case_geom(txt):
    nu = float(re.search(r'^nu\s+(\S+);', txt, re.M).group(1))
    m = re.search(r'\bmax\s*\(\s*(\S+)\s+(\S+)\s+(\S+)\s*\);', txt)
    mx = [float(v) for v in m.groups()]
    cells = [int(v) for v in re.search(r'cells\s*\(([^)]*)\)', txt
                                      ).group(1).split()]
    mf = re.search(r'force\s*\(\s*([0-9.eE+-]+)', txt)
    force = float(mf.group(1)) if mf else 0.0
    return dict(nu=nu, width=mx[0], height=mx[1], depth=mx[2],
                nx=cells[0], ny=cells[1], nz=cells[2], force=force)


# ------------------------------------------------------------ run helper
def run_case(binary, case_path, workdir, tag, substitutions=()):
    rd = os.path.join(workdir, tag)
    shutil.rmtree(rd, ignore_errors=True)
    os.makedirs(rd)
    txt = open(case_path).read()
    for pat, rep in substitutions:
        new, n = re.subn(pat, rep, txt, count=1)
        if n != 1:
            raise SystemExit("edit '%s' did not match in %s" % (pat, case_path))
        txt = new
    open(os.path.join(rd, "case.dict"), "w").write(txt)
    proc = subprocess.run([os.path.abspath(binary), "case.dict"],
                          capture_output=True, text=True, cwd=rd)
    out = proc.stdout + proc.stderr
    vtk = re.search(r'^\s*vtk\s+(\S+);', txt, re.M).group(1)
    return dict(rc=proc.returncode, out=out, dir=rd,
                vtu=os.path.join(rd, vtk))


# ------------------------------------------------------- 1D field helpers
def grad_1d(vals, dy, wall_value=0.0):
    n = len(vals)
    g = [0.0] * n
    g[0] = (0.5 * (vals[0] + vals[1]) - wall_value) / dy
    g[-1] = (wall_value - 0.5 * (vals[-1] + vals[-2])) / dy
    for i in range(1, n - 1):
        g[i] = (vals[i + 1] - vals[i - 1]) / (2.0 * dy)
    return g


def harm(a, b):
    return 2.0 * a * b / (a + b)


def f1_fn(k, w, y, cd, nu):
    arg = min(max(math.sqrt(k) / (BETA_STAR * w * y),
                  500.0 * nu / (y * y * w)),
              4.0 * SIGMA_W2 * k / (max(cd, 1e-10) * y * y))
    return math.tanh(arg ** 4)


def f2_fn(k, w, y, nu):
    return math.tanh(max(2.0 * math.sqrt(k) / (BETA_STAR * w * y),
                         500.0 * nu / (y * y * w)) ** 2)


def rethetat0(tu, dudsds, nu, us):
    if not (us > 0 and nu > 0):
        return 20.0
    tu = max(tu, 0.027)
    lam = 0.0
    thetat = 0.0
    for _ in range(50):
        lam0 = lam
        if tu <= 1.3:
            if dudsds <= 0:
                fl = 1.0 - (-12.986 * lam - 123.66 * lam * lam
                            - 405.689 * lam ** 3) * math.exp(-(tu / 1.5) ** 1.5)
            else:
                fl = 1.0 + 0.275 * (1.0 - math.exp(-35.0 * lam)) * math.exp(-tu / 0.5)
            thetat = (1173.51 - 589.428 * tu + 0.2196 / (tu * tu)) * fl * nu / us
        else:
            if dudsds <= 0:
                fl = 1.0 - (-12.986 * lam - 123.66 * lam * lam
                            - 405.689 * lam ** 3) * math.exp(-(tu / 1.5) ** 1.5)
            else:
                fl = 1.0 + 0.275 * (1.0 - math.exp(-35.0 * lam)) * math.exp(-2.0 * tu)
            thetat = 331.50 * (tu - 0.5658) ** (-0.671) * fl * nu / us
        lam = thetat * thetat / nu * dudsds
        lam = max(min(lam, 0.1), -0.1)
        if abs(lam - lam0) < 1e-6:
            break
    return max(thetat * us / nu, 20.0)


def rethc_of(rt):
    if rt <= 1870.0:
        return (rt - 396.035e-2 + 120.656e-4 * rt - 868.230e-6 * rt * rt
                + 696.506e-9 * rt ** 3 - 174.105e-12 * rt ** 4)
    return rt - 593.11 - 0.482 * (rt - 1870.0)


def flength_of(rt, fsub):
    if rt < 400.0:
        f = 398.189e-1 - 119.270e-4 * rt - 132.567e-6 * rt * rt
    elif rt < 596.0:
        f = (263.404 - 123.939e-2 * rt + 194.548e-5 * rt * rt
             - 101.695e-8 * rt ** 3)
    elif rt < 1200.0:
        f = 0.5 - 3e-4 * (rt - 596.0)
    else:
        f = 0.3188
    return f * (1.0 - fsub) + 40.0 * fsub


def fonset_of(rev, rc, rt_ratio):
    f1 = rev / (VNN * max(rc, 1e-12))
    f2 = min(max(f1, f1 ** 4), 2.0)
    f3 = max(1.0 - (max(rt_ratio, 0.0) / 2.5) ** 3, 0.0)
    return max(f2 - f3, 0.0)


def nut_sa_closure(chi):
    c = max(chi, 0.0)
    c3 = c * c * c
    return c3 / (c3 + CV1 ** 3)


def fw_sa(r):
    rr = max(r, 0.0)
    r6 = rr ** 6
    g = rr + CW2 * (r6 - rr)
    g6 = max(g, 0.0) ** 6
    c36 = CW3 ** 6
    return g * ((1.0 + c36) / (g6 + c36)) ** (1.0 / 6.0)


# ---------------------------------------------------- channel re-derivations
def sst_mix(f, dy, nu, blend_f3=False):
    n = len(f["y"])
    S = [abs(v) for v in grad_1d(f["Ux"], dy, 0.0)]
    gw = grad_1d(f["omega"], dy, 0.0)
    gk = grad_1d(f["k"], dy, 0.0)
    out = dict(S=S, F1=[0.0] * n, F2=[0.0] * n, sigK=[0.0] * n,
               sigW=[0.0] * n, gamW=[0.0] * n, betW=[0.0] * n,
               cross=[0.0] * n)
    for i in range(n):
        k, w, y = f["k"][i], f["omega"][i], f["yw"][i]
        cd = max(2.0 * SIGMA_W2 / w * gw[i] * gk[i], 1e-10)
        f1c = f1_fn(k, w, y, cd, nu)
        if blend_f3:
            ry = y * math.sqrt(max(k, 1e-12)) / nu
            f3 = math.exp(-((ry / 120.0) ** 8))
            f1c = max(f1c, f3)
        f2c = f2_fn(k, w, y, nu)
        out["F1"][i] = f1c
        out["F2"][i] = f2c
        out["sigK"][i] = f1c * SIGMA_K1 + (1.0 - f1c) * SIGMA_K2
        out["sigW"][i] = f1c * SIGMA_W1 + (1.0 - f1c) * SIGMA_W2
        out["gamW"][i] = f1c * GAMMA1 + (1.0 - f1c) * GAMMA2
        out["betW"][i] = f1c * BETA1 + (1.0 - f1c) * BETA2
        out["cross"][i] = (1.0 - f1c) * 2.0 * SIGMA_W2 / w * gw[i] * gk[i]
    return out


def residuals_sst_family(f, dy, A, vol, nu, bsl=False, blend_f3=False,
                         fdes=None):
    n = len(f["y"])
    m = sst_mix(f, dy, nu, blend_f3=blend_f3)
    kf, wf, nut = f["k"], f["omega"], f["nut"]
    prod = [nut[i] * m["S"][i] ** 2 for i in range(n)]
    pk = [prod[i] if bsl else min(prod[i], 10.0 * BETA_STAR * kf[i] * wf[i])
          for i in range(n)]
    gcK = [nu + nut[i] * m["sigK"][i] for i in range(n)]
    gcW = [nu + nut[i] * m["sigW"][i] for i in range(n)]
    worstK = worstW = 0.0
    for i in range(2, n - 2):
        B = 0.0
        for nb in (i - 1, i + 1):
            B += harm(gcK[i], gcK[nb]) * A / dy * (kf[i] - kf[nb])
        dfac = 1.0 if fdes is None else fdes[i]
        lhs = B + vol * BETA_STAR * wf[i] * kf[i] * dfac
        rhs = vol * pk[i]
        scale = max(abs(B), abs(lhs), abs(rhs), 1e-30)
        worstK = max(worstK, abs(lhs - rhs) / scale)

        B = 0.0
        for nb in (i - 1, i + 1):
            B += harm(gcW[i], gcW[nb]) * A / dy * (wf[i] - wf[nb])
        lhs = B + vol * m["betW"][i] * wf[i] * wf[i]
        if bsl:
            pom = m["gamW"][i] * m["S"][i] ** 2
        else:
            brad = max(A1 * wf[i], m["F2"][i] * m["S"][i])
            cap = 10.0 / A1 * BETA_STAR * wf[i] * brad
            pom = m["gamW"][i] * min(m["S"][i] ** 2, cap)
        rhs = vol * (pom + m["cross"][i])
        scale = max(abs(B), abs(lhs), abs(rhs), 1e-30)
        worstW = max(worstW, abs(lhs - rhs) / scale)
    return worstK, worstW, m


def residuals_komega(f, dy, A, vol, nu):
    n = len(f["y"])
    S = [abs(v) for v in grad_1d(f["Ux"], dy, 0.0)]
    kf, wf, nut = f["k"], f["omega"], f["nut"]
    prod = [nut[i] * S[i] ** 2 for i in range(n)]
    gc = [nu + nut[i] * SIGMA_KO for i in range(n)]
    worstK = worstW = 0.0
    for i in range(2, n - 2):
        B = 0.0
        for nb in (i - 1, i + 1):
            B += harm(gc[i], gc[nb]) * A / dy * (kf[i] - kf[nb])
        lhs = B + vol * BETA_STAR * wf[i] * kf[i]
        rhs = vol * prod[i]
        scale = max(abs(B), abs(lhs), abs(rhs), 1e-30)
        worstK = max(worstK, abs(lhs - rhs) / scale)

        B = 0.0
        for nb in (i - 1, i + 1):
            B += harm(gc[i], gc[nb]) * A / dy * (wf[i] - wf[nb])
        lhs = B + vol * BETA_KO * wf[i] * wf[i]
        rhs = vol * ALPHA_KO * (wf[i] / kf[i]) * prod[i]
        scale = max(abs(B), abs(lhs), abs(rhs), 1e-30)
        worstW = max(worstW, abs(lhs - rhs) / scale)
    return worstK, worstW


def residuals_gamma_retheta(f, dy, A, vol, nu):
    n = len(f["y"])
    m = sst_mix(f, dy, nu, blend_f3=True)
    kf, wf, nut = f["k"], f["omega"], f["nut"]
    gam, rt = f["gamma"], f["ReThetat"]
    S = m["S"]
    worstRt = worstG = 0.0
    for i in range(2, n - 2):
        us = max(abs(f["Ux"][i]), 1e-10)
        y = f["yw"][i]
        tu = max(100.0 * math.sqrt((2.0 / 3.0) * kf[i]) / us, 0.027)
        rt0 = rethetat0(tu, 0.0, nu, us)
        RT = kf[i] / (nu * wf[i])
        ybydelta = us * us / max(375.0 * S[i] * nu * max(rt[i], 0.0), 1e-20)
        reom = y * y * wf[i] / nu
        fwake = math.exp(-((reom / 1e5) ** 2))
        g1 = (gam[i] - 1.0 / CE2) / (1.0 - 1.0 / CE2)
        fthetat = min(max(fwake * math.exp(-(ybydelta ** 4)), 1.0 - g1 * g1), 1.0)
        tscale = 500.0 * nu / (us * us)
        p = C_THETAT / tscale * (1.0 - fthetat)
        diffRt = [SIGMA_THETAT * (nu + nut[j]) for j in range(n)]
        B = 0.0
        for nb in (i - 1, i + 1):
            B += harm(diffRt[i], diffRt[nb]) * A / dy * (rt[i] - rt[nb])
        lhs = B + vol * p * rt[i]
        rhs = vol * p * rt0
        scale = max(abs(B), abs(lhs), abs(rhs), 1e-30)
        worstRt = max(worstRt, abs(lhs - rhs) / scale)

        rc = rethc_of(rt[i])
        fsub = math.exp(-((y * y * wf[i]) / (200.0 * nu)) ** 4)
        fl = flength_of(rt[i], fsub)
        rev = y * y * S[i] / nu
        fonset = fonset_of(rev, rc, RT)
        pg = CA1 * fl * S[i] * math.sqrt(max(gam[i] * fonset, 0.0))
        eg = CA2 * S[i] * math.exp(-((RT / 4.0) ** 4)) * gam[i]
        diffG = [nu + nut[j] for j in range(n)]
        B = 0.0
        for nb in (i - 1, i + 1):
            B += harm(diffG[i], diffG[nb]) * A / dy * (gam[i] - gam[nb])
        lhs = B + vol * (CE1 * pg + CE2 * eg) * gam[i]
        rhs = vol * (pg + eg)
        scale = max(abs(B), abs(lhs), abs(rhs), 1e-30)
        worstG = max(worstG, abs(lhs - rhs) / scale)
    return worstRt, worstG


def shielding_lengths(f, dy, nu, cdes):
    """Re-derive the DDES and IDDES hybrid lengths and F_DES factors."""
    n = len(f["y"])
    vol = 4e-4 * dy
    delta = vol ** (1.0 / 3.0)
    S = [abs(v) for v in grad_1d(f["Ux"], dy, 0.0)]
    kf, wf, nut = f["k"], f["omega"], f["nut"]
    l_ddes = [0.0] * n
    l_iddes = [0.0] * n
    fdes_ddes = [0.0] * n
    fdes_iddes = [0.0] * n
    fdelay = [0.0] * n
    f_restore = [0.0] * n
    for i in range(n):
        k, w, y = kf[i], wf[i], f["yw"][i]
        l_rans = math.sqrt(k) / (BETA_STAR * w)
        l_les = cdes * delta
        f2c = f2_fn(k, w, y, nu)
        s = max(S[i], 1e-10)
        nut_sst = max(A1 * k / max(A1 * w, S[i] * f2c), 0.0)
        d = max(y, 1e-12)
        rd = (nut_sst + nu) / (KAPPA * KAPPA * d * d * s)
        fd = 1.0 - math.tanh((8.0 * rd) ** 3)
        lh = l_rans - fd * max(0.0, l_rans - l_les)
        l_ddes[i] = max(lh, 1e-12)
        fdes_ddes[i] = l_rans / l_ddes[i]
        fdelay[i] = fd

        alpha = max(0.25 - d / delta, -5.0)
        fb = min(2.0 * math.exp(-9.0 * alpha * alpha), 1.0)
        fhyb = max(1.0 - fd, fb)
        fhill = (2.0 * math.exp(-11.09 * alpha * alpha) if alpha > 0
                 else 2.0 * math.exp(-9.0 * alpha * alpha))
        rdn = min(nut_sst / (s * KAPPA * KAPPA * d * d), 10.0)
        ft = math.tanh((1.63 ** 2 * rdn) ** 3)
        fl = math.tanh((3.55 ** 2 * rdn) ** 10)
        famp = 1.0 - max(ft, fl)
        fr = max(fhill - 1.0, 0.0) * famp
        lhi = fhyb * (1.0 + fr) * l_rans + (1.0 - fhyb) * l_les
        l_iddes[i] = max(lhi, 1e-12)
        fdes_iddes[i] = l_rans / l_iddes[i]
        f_restore[i] = fr
    return dict(l_ddes=l_ddes, l_iddes=l_iddes, fdes_ddes=fdes_ddes,
                fdes_iddes=fdes_iddes, fdelay=fdelay, f_restore=f_restore)


# --------------------------------------------------- channel common checks
def parse_simple(out):
    m = re.search(r'SIMPLE done: iterations=(\d+) continuity=(\S+) '
                  r'momentum=(\S+) \((converged|NOT converged)\)', out)
    if not m:
        raise SystemExit("no SIMPLE convergence line")
    return int(m.group(1)), float(m.group(3)), m.group(4)


def parse_energy(out):
    m = re.search(r'energy: in (\S+) source (\S+) enthalpyOut (\S+) '
                  r'balance (\S+)', out)
    if not m:
        raise SystemExit("no energy balance line")
    return tuple(float(m.group(i)) for i in (1, 2, 3, 4))


def check_energy(chk, label, out, eps_vtu):
    q_in, src, h_out, bal = parse_energy(out)
    chk.check(src > 0 and abs(bal) <= 1e-4 * src and
              abs(abs(q_in) / src - 1.0) <= 1e-4 and
              abs(h_out) <= 1e-3 * src,
              "%s: energy balance closes with the wall heat (balance %.2e of %.2e)"
              % (label, bal, src))
    chk.check(eps_vtu > 0 and abs(eps_vtu / src - 1.0) <= 1e-5,
              "%s: reported source equals the volume integral of its eps closure "
              "(%.8e vs %.8e)" % (label, eps_vtu, src))
    return src


def check_channel_common(chk, label, res, f, geom, eps_vtu, tag):
    out = res["out"]
    n = geom["ny"]
    dy = geom["height"] / n
    chk.check(res["rc"] == 0 and "nan" not in out.lower(),
              "%s: solver exits cleanly without NaN" % label)
    it, mom, flag = parse_simple(out)
    chk.check(flag == "converged" and mom <= 1e-7 and it <= 500,
              "%s: SIMPLE converged in %d iterations (momentum %.2e)"
              % (label, it, mom))
    chk.check(len(f["y"]) == n and
              all(abs((f["y"][i + 1] - f["y"][i]) - dy) < 1e-9 * dy
                  for i in range(n - 1)),
              "%s: cell centres form a uniform column of %d cells (dy=%.5g)"
              % (label, n, dy))
    ut_exact = math.sqrt(geom["force"] * geom["height"] / 2.0)
    wm = re.search(r'turbulence: u_tau=(\S+) y\+ mean=(\S+) max=(\S+)', out)
    if not wm:
        raise SystemExit("%s: no wall report in log" % label)
    u_tau, yp_mean, yp_max = (float(wm.group(i)) for i in (1, 2, 3))
    chk.check(abs(u_tau / ut_exact - 1.0) < 1e-3,
              "%s: wall shear balances the body force (u_tau=%.6f, exact %.6f)"
              % (label, u_tau, ut_exact))
    chk.check(30.0 < yp_mean < 300.0 and yp_mean <= yp_max + 1e-9,
              "%s: wall layer sits in the wall-function band (y+ mean %.1f max %.1f)"
              % (label, yp_mean, yp_max))
    half = n // 2
    lower = f["Ux"][:half]
    upper = f["Ux"][half:][::-1]
    chk.check(all(b > a for a, b in zip(lower, lower[1:])),
              "%s: velocity rises monotonically from wall to centreline" % label)
    sym = max(abs(a - b) / max(b, 1e-30) for a, b in zip(lower, upper))
    chk.check(sym < 1e-6,
              "%s: profile is symmetric about the centreline (%.2e)" % (label, sym))
    src = check_energy(chk, label, out, eps_vtu)
    ub = sum(f["Ux"]) / n
    pump = geom["force"] * ub * geom["width"] * geom["height"] * geom["depth"]
    chk.check(0.3 < src / pump < 2.5,
              "%s: dissipation source is of pump-power order (source/pump %.3f)"
              % (label, src / pump))
    return ub, u_tau, ut_exact


# ------------------------------------------------------------ SA analysis
def analyze_sa(chk, res, geom, dy):
    out = res["out"]
    label = "spalartAllmaras"
    chk.check(res["rc"] == 0 and "nan" not in out.lower(),
              "%s: solver exits cleanly without NaN" % label)
    it, mom, flag = parse_simple(out)
    chk.check(flag == "converged" and mom <= 1e-7 and it <= 500,
              "%s: SIMPLE converged in %d iterations (momentum %.2e)"
              % (label, it, mom))
    chk.check("turbulence spalartAllmaras: uRef=" in out,
              "%s: initialization reports the model and reference velocity" % label)
    f = sorted_column(parse_vtu(res["vtu"]), geom["height"])
    n = len(f["y"])
    nu = geom["nu"]
    A = geom["width"] * geom["depth"]
    vol = A * dy
    chk.check(n == geom["ny"] and
              all(abs((f["y"][i + 1] - f["y"][i]) - dy) < 1e-9 * dy
                  for i in range(n - 1)),
              "%s: mesh resolved to %d uniform cells of dy=%.5g (y+ ~ %.1f)"
              % (label, n, dy, 0.6245 * (dy / 2) / nu))
    chk.check("nuTilda" in f["names"] and "nut" in f["names"]
              and "k" not in f["names"] and "omega" not in f["names"],
              "%s: transports and writes only nuTilda/nut (no k or omega fields)"
              % label)
    U, nut, nuT = f["Ux"], f["nut"], f["nuTilda"]

    # momentum balance with purely molecular wall shear:
    # 2 nu A U0/(dy/2) = force A H  ->  U0 = force H dy/(4 nu)
    u0_exact = geom["force"] * geom["height"] * dy / (4.0 * nu)
    chk.check(abs(U[0] / u0_exact - 1.0) < 1e-4,
              "%s: wall shear is molecular and balances the body force "
              "(U0=%.8f, exact %.8f)" % (label, U[0], u0_exact))
    half = n // 2
    lower = U[:half]
    upper = U[half:][::-1]
    chk.check(all(b > a for a, b in zip(lower, lower[1:])),
              "%s: velocity rises monotonically from wall to centreline" % label)
    sym = max(abs(a - b) / max(b, 1e-30) for a, b in zip(lower, upper))
    nutsym = max(abs(nut[i] - nut[n - 1 - i]) / nut[i] for i in range(half))
    chk.check(sym < 1e-6 and nutsym < 1e-6,
              "%s: velocity and nut profiles are symmetric (%.2e / %.2e)"
              % (label, sym, nutsym))
    chk.check(all(0.0 < v for v in nuT) and all(v > 0.0 for v in nut),
              "%s: nuTilda and nut stay positive in every cell" % label)

    # cell-wise nut closure
    worst_nut = max(abs(nut[i] / (nuT[i] * nut_sa_closure(nuT[i] / nu)) - 1.0)
                    for i in range(n))
    chk.check(worst_nut < 1e-8,
              "%s: nut = nuTilda fv1(nuTilda/nu) in every cell (worst %.2e)"
              % (label, worst_nut))

    # discrete nuTilda balance, all cells, wall faces Dirichlet 0 and nu/sigma
    S = [abs(v) for v in grad_1d(U, dy, 0.0)]
    gN = grad_1d(nuT, dy, 0.0)
    gc = [nu + nuT[j] for j in range(n)]
    worst = 0.0
    for i in range(n):
        d = f["yw"][i]
        chi = nuT[i] / nu
        f1 = nut_sa_closure(chi)
        f2 = 1.0 - chi / (1.0 + chi * f1)
        st = max(S[i] + nuT[i] * f2 / (KAPPA * KAPPA * d * d), 0.3 * S[i])
        ft2 = CT3 * math.exp(-CT4 * chi * chi)
        prod = CB1 * (1.0 - ft2) * st * nuT[i]
        r = min(nuT[i] / (st * KAPPA * KAPPA * d * d), R_LIMIT) if st > 0 else R_LIMIT
        cw = CW1 * fw_sa(r) - (CB1 / (KAPPA * KAPPA)) * ft2
        cross = CB2 / SIGMA_SA * gN[i] * gN[i]
        B = 0.0
        if i > 0:
            gf = harm(gc[i], gc[i - 1]) / SIGMA_SA
            B += gf * A / dy * (nuT[i] - nuT[i - 1])
        else:
            B += (nu / SIGMA_SA) * A / (dy / 2.0) * nuT[i]
        if i < n - 1:
            gf = harm(gc[i], gc[i + 1]) / SIGMA_SA
            B += gf * A / dy * (nuT[i] - nuT[i + 1])
        else:
            B += (nu / SIGMA_SA) * A / (dy / 2.0) * nuT[i]
        if cw > 0.0:
            sp = vol * cw * nuT[i] / (d * d)
            rhs = vol * (prod + cross)
        else:
            sp = 0.0
            rhs = vol * (prod + cross) - vol * cw * nuT[i] * nuT[i] / (d * d)
        lhs = B + sp * nuT[i]
        scale = max(abs(B), abs(lhs), abs(rhs), 1e-30)
        worst = max(worst, abs(lhs - rhs) / scale)
    chk.check(worst < 1e-5,
              "%s: nuTilda transport balance closes with Dirichlet walls "
              "(worst rel residual %.2e)" % (label, worst))

    src_vtu = vol * sum(nut[i] * S[i] ** 2 for i in range(n))
    src = check_energy(chk, label, out, src_vtu)
    chk.check(src > 0, "%s: turbulent dissipation source is positive" % label)
    tm = re.search(r'energy: Tmin (\S+) Tmax (\S+)', out)
    if not tm:
        raise SystemExit("%s: no Tmin/Tmax report" % label)
    chk.check(float(tm.group(1)) > 300.0 and float(tm.group(2)) > float(tm.group(1)),
              "%s: walls heat the fluid above 300 K (Tmin %.1f max %.1f)"
              % (label, float(tm.group(1)), float(tm.group(2))))
    return sum(U) / n


# ------------------------------------------------------------ plate helpers
def plate_grid(f):
    xs = sorted(set(round(v, 6) for v in f["x"]))
    ys = sorted(set(round(v, 6) for v in f["y"]))
    grid = {}
    for i in range(len(f["x"])):
        xi = min(range(len(xs)), key=lambda k: abs(xs[k] - f["x"][i]))
        yi = min(range(len(ys)), key=lambda k: abs(ys[k] - f["y"][i]))
        grid[(xi, yi)] = i
    return xs, ys, grid


def analyze_plate(chk, res, tag, intensity, gamma_inlet, expect_gamma_one):
    label = "plate[%s]" % tag
    out = res["out"]
    chk.check(res["rc"] == 0 and "nan" not in out.lower(),
              "%s: solver exits cleanly without NaN" % label)
    it, mom, flag = parse_simple(out)
    chk.check(flag == "converged" and mom <= 1e-4 and it <= 300,
              "%s: SIMPLE converged in %d iterations (momentum %.2e)"
              % (label, it, mom))
    m = re.search(r'gammaReTheta: gammaInlet=(\S+) ReThetat0 mean=(\S+)', out)
    if not m:
        raise SystemExit("%s: no gammaReTheta report in log" % label)
    gin_log, rtmean_log = float(m.group(1)), float(m.group(2))
    k0 = 1.5 * (8.0 * intensity) ** 2
    tu0 = max(100.0 * math.sqrt((2.0 / 3.0) * k0) / 8.0, 0.027)
    rt0 = rethetat0(tu0, 0.0, 1.5e-5, 8.0)
    chk.check(abs(gin_log - gamma_inlet) < 1e-9,
              "%s: gammaInlet=%.3g is read from the case" % (label, gin_log))
    chk.check(abs(rtmean_log / rt0 - 1.0) < 1e-3,
              "%s: ReThetat0 mean follows the Langtry-Menter correlation "
              "(%.4f vs %.4f, I=%.2f)" % (label, rtmean_log, rt0, intensity))
    f = parse_vtu(res["vtu"])
    chk.check("gamma" in f["names"] and "ReThetat" in f["names"],
              "%s: writes gamma and ReThetat fields" % label)
    xs, ys, grid = plate_grid(f)
    nx, ny = len(xs), len(ys)
    chk.check(nx == 30 and ny == 10,
              "%s: coarse 30 x 10 grid mapped from cell centres" % label)
    gam, rt = f["gamma"], f["ReThetat"]
    chk.check(all(-1e-12 <= v <= 1.0 + 1e-12 for v in gam),
              "%s: gamma stays within [0, 1]" % label)
    chk.check(all(v >= 20.0 for v in rt),
              "%s: ReThetat stays at or above its 20 floor" % label)
    rt_mean = sum(rt) / len(rt)

    if expect_gamma_one:
        chk.check(min(gam) >= 0.9999,
                  "%s: gamma stays ~1 everywhere at gammaInlet=1 (min %.8f)"
                  % (label, min(gam)))
        return rt_mean, gam, ys, grid, nx, ny

    chk.check(min(gam) < 0.1 and max(gam) > 0.999999,
              "%s: gamma spans a low-inlet and a fully-intermittent region "
              "(min %.4f max %.4f)" % (label, min(gam), max(gam)))
    rows = (1, ny - 1)
    mono_ok, first_ok, last_ok = True, True, True
    for row in rows:
        gs = [gam[grid[(xi, row)]] for xi in range(nx)]
        for a, b in zip(gs, gs[1:]):
            if b < a - 1e-7:
                mono_ok = False
        if row == 1:
            first_ok = first_ok and gs[0] < 0.5 and gs[-1] > 0.99
        if row == ny - 1:
            first_ok = first_ok and abs(gs[0] - gamma_inlet) < 0.03
            last_ok = last_ok and gs[-1] > 0.3 and gs[-1] > 3.0 * gs[0]
    chk.check(mono_ok,
              "%s: gamma grows monotonically downstream in the near-wall and outer rows"
              % label)
    chk.check(first_ok and last_ok,
              "%s: gamma starts near gammaInlet=%.2g and grows to full "
              "intermittency downstream" % (label, gamma_inlet))
    return rt_mean, gam, ys, grid, nx, ny


def main():
    if len(sys.argv) != 5:
        raise SystemExit(__doc__)
    simple_bin, piso_bin, case_dir, workdir = sys.argv[1:5]
    channel_case = os.path.join(case_dir, "channel.dict")
    plate_case = os.path.join(case_dir, "plate.dict")
    sa_case = os.path.join(case_dir, "saChannel.dict")
    shutil.rmtree(workdir, ignore_errors=True)
    os.makedirs(workdir)
    chk = Checks()
    ch_txt = open(channel_case).read()
    geom = case_geom(ch_txt)
    dy = geom["height"] / geom["ny"]
    A = geom["width"] * geom["depth"]
    vol = A * dy
    nu = geom["nu"]

    # ---------------------------------------------------------- refusals
    model_sub = lambda m: [(r'(model\s+)\w+(\s*;)', r'\g<1>%s\2' % m)]

    probe = run_case(simple_bin, channel_case, workdir, "unknown",
                     [(r'(model\s+)\w+(\s*;)',
                       r'\g<1>kLlama\2')])
    msg = probe["out"]
    chk.check(probe["rc"] != 0 and "unknown model" in msg and
              all(n in msg for n in ("spalartAllmaras", "kOmega", "kOmegaBSL",
                                     "gammaReTheta", "ddes", "iddes")),
              "unknown turbulence model is refused and lists the new family")
    probe = run_case(simple_bin, channel_case, workdir, "badGamma",
                     model_sub("gammaReTheta") +
                     [(r'gammaInlet\s+\S+;', 'gammaInlet 1.5;')])
    chk.check(probe["rc"] != 0 and "gammaInlet" in probe["out"],
              "gammaInlet outside [0,1] is refused by config validation")
    probe = run_case(simple_bin, channel_case, workdir, "badCdes",
                     model_sub("ddes") +
                     [(r'C_DES\s+\S+;', 'C_DES 0;')])
    chk.check(probe["rc"] != 0 and "C_DES" in probe["out"],
              "non-positive C_DES is refused by the DES hybrid model")
    probe = run_case(simple_bin, channel_case, workdir, "badCdesI",
                     model_sub("iddes") +
                     [(r'C_DES\s+\S+;', 'C_DES -0.2;')])
    chk.check(probe["rc"] != 0 and "C_DES" in probe["out"],
              "non-positive C_DES is refused by IDDES")

    # ------------------------------------------------------- channel runs
    ub = {}
    for model in ("kOmega", "kOmegaBSL", "kOmegaSST", "ddes", "iddes",
                  "gammaReTheta"):
        res = run_case(simple_bin, channel_case, workdir, "channel_" + model,
                       model_sub(model))
        f = sorted_column(parse_vtu(res["vtu"]), geom["height"])
        lab = "channel %s" % model
        eps = [BETA_STAR * f["k"][i] * f["omega"][i]
               for i in range(len(f["y"]))]
        eps_vtu = vol * sum(eps)
        b, u_tau, ut_exact = check_channel_common(
            chk, lab, res, f, geom, eps_vtu, model)
        ub[model] = b
        n = len(f["y"])
        kf, wf, nut = f["k"], f["omega"], f["nut"]
        if model in ("kOmega", "kOmegaBSL"):
            rel = max(abs(nut[i] / (kf[i] / wf[i]) - 1.0) for i in range(n))
            chk.check(rel < 1e-8,
                      "%s: nut = k/omega in every cell (worst %.2e)" % (lab, rel))
            k0 = ut_exact * ut_exact / math.sqrt(BETA_STAR)
            w0 = ut_exact / (math.sqrt(BETA_STAR) * KAPPA * (dy / 2.0))
            chk.check(abs(kf[0] / k0 - 1.0) < 1e-4 and
                      abs(wf[0] / w0 - 1.0) < 1e-4 and
                      abs(kf[-1] / k0 - 1.0) < 1e-4,
                      "%s: wall cells carry the log-layer pair k=%.5f omega=%.2f"
                      % (lab, kf[0], wf[0]))
            chk.check(abs(nut[0] / (KAPPA * ut_exact * (dy / 2.0)) - 1.0) < 1e-3,
                      "%s: wall-cell nut equals kappa u_tau dy/2 (%.6e)"
                      % (lab, nut[0]))
        if model == "kOmega":
            rk, rw = residuals_komega(f, dy, A, vol, nu)
            chk.check(rk < 1e-5 and rw < 1e-5,
                      "%s: k and omega balances close with the Wilcox constants "
                      "(%.2e / %.2e)" % (lab, rk, rw))
        elif model == "kOmegaBSL":
            rk, rw, mix = residuals_sst_family(
                f, dy, A, vol, nu, bsl=True)
            chk.check(rk < 1e-5 and rw < 1e-5,
                      "%s: k and omega balances close with the BSL blending and "
                      "cross-diffusion (%.2e / %.2e)" % (lab, rk, rw))
            chk.check(min(mix["F1"]) < 0.5 and max(mix["F1"]) > 0.99,
                      "%s: F1 spans the near-wall and outer limits (%.3f..%.3f)"
                      % (lab, min(mix["F1"]), max(mix["F1"])))
        elif model in ("kOmegaSST", "ddes", "iddes"):
            fdes = None
            if model != "kOmegaSST":
                sh = shielding_lengths(f, dy, nu, 0.61)
                if model == "ddes":
                    key = "ddesLength"
                    lpred = sh["l_ddes"]
                    fdes = sh["fdes_ddes"]
                else:
                    key = "iddesLength"
                    lpred = sh["l_iddes"]
                    fdes = sh["fdes_iddes"]
                chk.check(key in f["names"] and
                          ("iddesLength" in f["names"]) == (model == "iddes")
                          and ("ddesLength" in f["names"]) == (model == "ddes"),
                          "%s: writes exactly its %s length field" % (lab, key))
                lerr = max(abs(f[key][i] / lpred[i] - 1.0) for i in range(n))
                chk.check(lerr < 1e-5,
                          "%s: %s re-derived from k, omega, nut and S (worst %.2e)"
                          % (lab, key, lerr))
                if model == "ddes":
                    chk.check(max(abs(v - 1.0) for v in fdes) > 1e-4 and
                              all(v > 0.0 for v in fdes),
                              "%s: DDES shielding moves F_DES off unity somewhere "
                              "(%.4f..%.4f)" % (lab, min(fdes), max(fdes)))
                    sh_i = shielding_lengths(f, dy, nu, 0.61)["l_iddes"]
                    diff_len = max(abs(sh_i[i] - sh["l_ddes"][i]) / sh["l_ddes"][i]
                                   for i in range(n))
                    chk.check(diff_len > 1e-3,
                              "%s: IDDES blending differs from DDES on the same "
                              "fields (max %.2e)" % (lab, diff_len))
                else:
                    chk.check(min(fdes) < 0.9 and max(fdes) > 0.99,
                              "%s: IDDES wall restoration lowers F_DES below RANS "
                              "(%.3f..%.4f)" % (lab, min(fdes), max(fdes)))
                    chk.check(max(sh["f_restore"]) > 1e-3,
                              "%s: IDDES restoration function f_e is active "
                              "(max %.3f)" % (lab, max(sh["f_restore"])))
            rk, rw, mix = residuals_sst_family(
                f, dy, A, vol, nu, bsl=False, fdes=fdes)
            chk.check(rk < 1e-5 and rw < 1e-5,
                      "%s: k and omega balances close with the SST closure%s "
                      "(%.2e / %.2e)"
                      % (lab, " and F_DES" if fdes is not None else "", rk, rw))
            if model == "kOmegaSST":
                rel = max(abs(nut[i] / (A1 * kf[i] / max(
                    A1 * wf[i], mix["F2"][i] * mix["S"][i])) - 1.0)
                    for i in range(n))
                chk.check(rel < 1e-6,
                          "%s: nut follows the SST Bradshaw limiter (worst %.2e)"
                          % (lab, rel))
        elif model == "gammaReTheta":
            chk.check("gamma" in f["names"] and "ReThetat" in f["names"],
                      "%s: writes gamma and ReThetat" % lab)
            gam = f["gamma"]
            chk.check(min(gam) >= 1.0 - 1e-6 and max(gam) <= 1.0 + 1e-12,
                      "%s: gamma stays at its unit inlet value (%.10f..%.10f)"
                      % (lab, min(gam), max(gam)))
            ret = f["ReThetat"]
            chk.check(min(ret) > 20.0 and max(ret) < 400.0,
                      "%s: transported ReThetat stays in its physical band "
                      "(%.1f..%.1f)" % (lab, min(ret), max(ret)))
            rel = max(abs(nut[i] / (A1 * kf[i] / max(
                A1 * wf[i], f2_fn(kf[i], wf[i], f["yw"][i], nu) * abs(
                    grad_1d(f["Ux"], dy, 0.0)[i]))) - 1.0)
                for i in range(n))
            chk.check(rel < 1e-6,
                      "%s: nut follows the SST closure at gamma=1 (worst %.2e)"
                      % (lab, rel))
            rrt, rg = residuals_gamma_retheta(f, dy, A, vol, nu)
            chk.check(rrt < 1e-5 and rg < 1e-5,
                      "%s: ReThetat and gamma transport balances close under the "
                      "Langtry-Menter closure (%.2e / %.2e)" % (lab, rrt, rg))

    # ordering and distinctness that prove each closure is live
    chk.check(ub["kOmega"] < ub["kOmegaBSL"] < ub["kOmegaSST"],
              "bulk velocity orders the omega models kOmega < kOmegaBSL < "
              "kOmegaSST (%.4f < %.4f < %.4f)"
              % (ub["kOmega"], ub["kOmegaBSL"], ub["kOmegaSST"]))
    chk.check(ub["kOmegaBSL"] / ub["kOmega"] - 1.0 > 0.05 and
              ub["kOmegaSST"] / ub["kOmegaBSL"] - 1.0 > 0.05,
              "the Wilcox, BSL and SST closures move Ub by >5%% each "
              "(+%.1f%%, +%.1f%%)"
              % (100.0 * (ub["kOmegaBSL"] / ub["kOmega"] - 1.0),
                 100.0 * (ub["kOmegaSST"] / ub["kOmegaBSL"] - 1.0)))
    chk.check(abs(ub["gammaReTheta"] / ub["kOmegaSST"] - 1.0) < 1e-3,
              "gammaReTheta at gammaInlet=1 reproduces SST (%.4f vs %.4f)"
              % (ub["gammaReTheta"], ub["kOmegaSST"]))
    chk.check(abs(ub["ddes"] / ub["kOmegaSST"] - 1.0) < 0.01,
              "DDES stays close to SST on the shielded channel (%.4f vs %.4f)"
              % (ub["ddes"], ub["kOmegaSST"]))
    chk.check(abs(ub["iddes"] / ub["ddes"] - 1.0) > 0.002,
              "IDDES restoration shifts Ub off DDES (%.4f vs %.4f, %.2f%%)"
              % (ub["iddes"], ub["ddes"],
                 100.0 * (ub["iddes"] / ub["ddes"] - 1.0)))

    # ------------------------------------------------------------- SA run
    sa_txt = open(sa_case).read()
    sa_geom = case_geom(sa_txt)
    sa_dy = sa_geom["height"] / sa_geom["ny"]
    res = run_case(simple_bin, sa_case, workdir, "channel_sa")
    analyze_sa(chk, res, sa_geom, sa_dy)

    # ----------------------------------------------------------- plate runs
    rt_means = {}
    for tag, inten, gin, one in (("a", 0.03, 1.0, True),
                                 ("b", 0.03, 0.05, False),
                                 ("c", 0.08, 0.05, False)):
        res = run_case(simple_bin, plate_case, workdir, "plate_" + tag, [
            (r'intensity\s+\S+;', 'intensity   %g;' % inten),
            (r'gammaInlet\s+\S+;', 'gammaInlet  %g;' % gin),
        ])
        rt_means[tag] = analyze_plate(chk, res, tag, inten, gin, one)[0]
    chk.check(rt_means["a"] / rt_means["b"] - 1.0 > 0.02,
              "gammaInlet=1 lifts mean ReThetat above the transitional case "
              "(%.2f vs %.2f)" % (rt_means["a"], rt_means["b"]))
    ratio = rt_means["c"] / rt_means["b"]
    chk.check(0.3 < ratio < 0.7,
              "higher inlet turbulence lowers ReThetat via the correlation "
              "(%.2f vs %.2f, ratio %.3f)"
              % (rt_means["c"], rt_means["b"], ratio))

    # ----------------------------------------------------- PISO transient
    res = run_case(piso_bin, channel_case, workdir, "piso_gamma",
                   model_sub("gammaReTheta") + [
                       (r'endTime\s+\S+;', 'endTime       0.5;'),
                       (r'reportEvery\s+\S+;', 'reportEvery   125;'),
                   ])
    out = res["out"]
    pd = re.search(r'piso done: steps (\d+) endTime (\S+) maxCorrectors (\d+) '
                   r'worstContinuity (\S+)', out)
    chk.check(res["rc"] == 0 and "nan" not in out.lower() and pd is not None
              and int(pd.group(1)) == 125,
              "gammaReTheta PISO transient runs 125 steps to endTime 0.5")
    if pd is not None:
        fp = sorted_column(parse_vtu(res["vtu"]), geom["height"])
        chk.check("gamma" in fp["names"] and "ReThetat" in fp["names"] and
                  all(0.0 <= v <= 1.0 for v in fp["gamma"]) and
                  min(fp["gamma"]) > 0.99 and min(fp["ReThetat"]) > 20.0 and
                  min(fp["k"]) > 0.0 and min(fp["omega"]) > 0.0,
                  "gammaReTheta transient keeps gamma in [0,1] near the inlet "
                  "value with finite positive k, omega and ReThetat")

    print("\n%d checks, %d failed" % (chk.total, chk.failed))
    if chk.failed:
        raise SystemExit("turbulence family verification FAILED")
    shutil.rmtree(workdir, ignore_errors=True)
    print("turbulence family verification passed")


if __name__ == "__main__":
    main()
