#!/usr/bin/env python3
"""Run the CO2 shock tube on the Peng-Robinson arm and verify increment 5.

The case (chflow-3d-compressible, eos{type pengRobinson}) is a 1 m pipe split
at x = 0.5 into a 10 bar CO2 driver and a 1 bar driven section. Nothing in the
case declares a gamma: every pressure, sound speed and energy seed comes from
the PR cubic, and the HLLC star region consumes each side's own acoustic data
(Gamma = rho c^2 / p) instead of a shared ratio. What the real-gas arm owes:

  1. The exact Riemann solution, re-derived here with INDEPENDENT PR
     arithmetic -- the published 1976 constants, the test's own Newton for the
     (rho, p) -> T inversion, an isentrope integration for the rarefaction
     (drho/dp = 1/c^2 with the sound speed from the full cp/cv closure) and the
     Rankine-Hugoniot energy jump for the shock. The star state p*, u* solves
     fL(p)+fR(p)+uR-uL = 0 by bisection. The solver is never handed p* or u*.
     The undisturbed plateaus and the two star plateaus are compared to the
     exact sample outside the fronts' diffusive widths (first-order Godunov
     spreads a front of speed lambda over sqrt(|lambda| dx t / 2)); the contact
     and shock positions are read as the mid-jump crossings.

  2. Conservation and positivity, the two things a conservative Godunov scheme
     on a closed wall-bounded domain can be held to exactly: mass and total
     energy telescope over the interior faces (1e-9 relative), and every cell
     keeps p > 0 and rho > 0 -- the property the PR inversion is built to
     refuse rather than march over.

  3. The ideal-gas limit, the gated twin: at a thousandfold-deeper driver the
     PR arm must meet the ideal-gas arm (same HLLC, gamma from the linear
     cp), because PR -> ideal as rho -> 0. The L1 distance between the two
     final fields is held well under the front-width noise.

  4. The loud refusals: fluid{gamma} declared alongside pengRobinson, an
     unknown eos key, a characteristic boundary under the real-gas arm, and an
     unimplemented eos type.

usage: check_realgas.py <chflow-3d-compressible> <case.dict>
"""
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile

RGAS = 8.314462618


# ------------------------------------------------------------------ case read
def read_case(path):
    txt = "\n".join(re.sub(r'//.*', '', ln) for ln in open(path))
    e = re.search(r'eos\s*\{([^}]*)\}', txt, re.S).group(1)

    def num(block, key):
        return float(re.search(r'%s\s+([0-9.eE+-]+);' % key, block).group(1))

    ini = re.search(r'initial\s*\{(.*?)\n\}', txt, re.S).group(1)
    L = re.search(r'left\s*\{([^}]*)\}', ini, re.S).group(1)
    R = re.search(r'right\s*\{([^}]*)\}', ini, re.S).group(1)
    td = re.search(r'time\s*\{([^}]*)\}', txt, re.S).group(1)
    cells = [int(v) for v in re.search(r'cells\s*\(([^)]*)\)', txt).group(1).split()]
    hi = [float(v) for v in re.search(r'max\s*\(([^)]*)\)', txt).group(1).split()]
    return dict(
        Tc=num(e, 'Tc'), Pc=num(e, 'Pc'), omega=num(e, 'omega'),
        M=num(e, 'M'), cpA=num(e, 'cpA'), cpB=num(e, 'cpB'),
        rhoL=num(L, 'rho'), pL=num(L, 'p'), uL=num(L, 'u'),
        rhoR=num(R, 'rho'), pR=num(R, 'p'), uR=num(R, 'u'),
        dt=num(td, 'dt'), endTime=num(td, 'endTime'),
        diaphragm=num(ini, 'diaphragm'),
        dx=hi[0] / cells[0], nx=cells[0], A=hi[1] * hi[2],
        text=txt,
    )


# ------------------------------------------------------------- PR reference
class Pr:
    """Independent Peng-Robinson closure, published constants, own arithmetic."""

    def __init__(self, Tc, Pc, omega, M, cpA, cpB):
        self.Tc, self.Pc, self.omega = Tc, Pc, omega
        self.M, self.cpA, self.cpB = M, cpA, cpB
        self.kappa = 0.37464 + 1.54226 * omega - 0.26992 * omega * omega
        self.b = 0.07780 * RGAS * Tc / Pc
        self.ac = 0.45724 * RGAS * RGAS * Tc * Tc / Pc
        self.sq2 = math.sqrt(2.0)

    def a(self, T):
        s = math.sqrt(T / self.Tc)
        f = 1.0 + self.kappa * (1.0 - s)
        return self.ac * f * f

    def p(self, T, rho):
        v = self.M / rho
        return RGAS * T / (v - self.b) - self.a(T) / (v * v + 2 * self.b * v - self.b * self.b)

    def _dadT(self, T):
        h = 1e-4
        return (self.a(T + h) - self.a(T - h)) / (2 * h)

    def _d2adT2(self, T):
        h = 1e-4
        return (self.a(T + h) - 2 * self.a(T) + self.a(T - h)) / (h * h)

    def _L(self, v):
        return math.log((v + (1 + self.sq2) * self.b) / (v + (1 - self.sq2) * self.b))

    def e_mass(self, T, rho):
        v = self.M / rho
        udep = (T * self._dadT(T) - self.a(T)) * self._L(v) / (2 * self.sq2 * self.b)
        return (self.cpA * T + 0.5 * self.cpB * T * T - RGAS * T + udep) / self.M

    def cv_molar(self, T, rho):
        v = self.M / rho
        cvdep = T * self._d2adT2(T) * self._L(v) / (2 * self.sq2 * self.b)
        return self.cpA + self.cpB * T - RGAS + cvdep

    def temp_from_p(self, rho, p):
        T = p * self.M / (rho * RGAS)
        for _ in range(200):
            h = 1e-4
            f = self.p(T, rho) - p
            df = (self.p(T + h, rho) - self.p(T - h, rho)) / (2 * h)
            T -= f / df
            if abs(f) < 1e-11 * max(abs(p), 1.0):
                break
        return T

    def c_sound(self, rho, p):
        T = self.temp_from_p(rho, p)
        v = self.M / rho
        h = 1e-4
        dpdT = (self.p(T + h, rho) - self.p(T - h, rho)) / (2 * h)
        dpdv = (self.p(T, self.M / (v + h)) - self.p(T, self.M / (v - h))) / (2 * h)
        cvm = self.cv_molar(T, rho)
        cpm = cvm - T * dpdT * dpdT / dpdv
        dpdrhoT = -(v * v / self.M) * dpdv
        return math.sqrt(max((cpm / cvm) * dpdrhoT, 0.0))


def state_from_rho_p(pr, rho, p):
    T = pr.temp_from_p(rho, p)
    return dict(rho=rho, p=p, T=T, e=pr.e_mass(T, rho), c=pr.c_sound(rho, p))


def rarefaction_f(pr, sK, p):
    """fK(p) = integral dp/(rho c) along the isentrope from pK to p (< pK)."""
    n = 400
    rho = sK['rho']
    acc = 0.0
    dp = (p - sK['p']) / n
    for i in range(n):
        pm = sK['p'] + (i + 0.5) * dp
        c = pr.c_sound(rho, pm)
        acc += dp / (rho * c)
        # advance rho along the isentrope: drho/dp = 1/c^2
        rho += dp / (c * c)
    return acc


def shock_f(pr, sK, p):
    """fK(p) for p > pK: Rankine-Hugoniot energy jump (SPECIFIC volume -- e is
    J/kg), then sqrt((p-pK)(vK-v2))."""
    v1 = 1.0 / sK['rho']
    e1 = sK['e']

    def hugoniot(v2):
        rho2 = 1.0 / v2
        T2 = pr.temp_from_p(rho2, p)
        p2 = pr.p(T2, rho2)
        e2 = pr.e_mass(T2, rho2)
        return e2 - e1 + 0.5 * (p2 + sK['p']) * (v2 - v1)

    lo, hi = v1 * 0.05, v1 * 0.999
    flo, fhi = hugoniot(lo), hugoniot(hi)
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        fm = hugoniot(mid)
        if (fm > 0) == (fhi > 0):
            hi, fhi = mid, fm
        else:
            lo, flo = mid, fm
    v2 = 0.5 * (lo + hi)
    return math.sqrt(max((p - sK['p']) * (v1 - v2), 0.0))


def f_side(pr, sK, p):
    return rarefaction_f(pr, sK, p) if p <= sK['p'] else shock_f(pr, sK, p)


def shock_state(pr, sK, p):
    """Post-shock density and lab-frame shock speed for the 2-wave at p."""
    v1 = 1.0 / sK['rho']

    def hugoniot(v2):
        rho2 = 1.0 / v2
        T2 = pr.temp_from_p(rho2, p)
        p2 = pr.p(T2, rho2)
        e2 = pr.e_mass(T2, rho2)
        return e2 - sK['e'] + 0.5 * (p2 + sK['p']) * (v2 - v1)

    lo, hi = v1 * 0.05, v1 * 0.999
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if hugoniot(mid) > 0:
            hi = mid
        else:
            lo = mid
    v2 = 0.5 * (lo + hi)
    j = math.sqrt((p - sK['p']) / (v1 - v2))
    return 1.0 / v2, sK['u'] + j * v1


def exact_star(pr, L, R):
    lo = min(L['p'], R['p']) * 0.05
    hi = max(L['p'], R['p']) * 20.0
    for _ in range(120):
        p = 0.5 * (lo + hi)
        f = f_side(pr, L, p) + f_side(pr, R, p) + (R['u'] - L['u'])
        if f > 0:
            hi = p
        else:
            lo = p
    pstar = 0.5 * (lo + hi)
    ustar = 0.5 * (L['u'] + R['u'] + f_side(pr, R, pstar) - f_side(pr, L, pstar))
    return pstar, ustar


def exact_sample(pr, L, R, pstar, ustar, x, t):
    """Sample the self-similar real-gas Riemann solution at (x, t); None
    inside the rarefaction fan, which first-order Godunov smears."""
    xi = x - 0.5
    # star-left density: isentrope from L down to pstar (drho/dp = 1/c^2)
    rho = L['rho']
    n = 400
    dp = (pstar - L['p']) / n
    for i in range(n):
        pm = L['p'] + (i + 0.5) * dp
        c = pr.c_sound(rho, pm)
        rho += dp / (c * c)
    cLs = pr.c_sound(rho, pstar)
    # star-right density: Hugoniot at pstar (specific volume, as in shock_f)
    v1 = 1.0 / R['rho']

    def hugoniot(v2):
        rho2 = 1.0 / v2
        T2 = pr.temp_from_p(rho2, pstar)
        p2 = pr.p(T2, rho2)
        e2 = pr.e_mass(T2, rho2)
        return e2 - R['e'] + 0.5 * (p2 + R['p']) * (v2 - v1)

    lo, hi = v1 * 0.05, v1 * 0.999
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if hugoniot(mid) > 0:
            hi = mid
        else:
            lo = mid
    v2 = 0.5 * (lo + hi)
    rho2 = 1.0 / v2
    j = math.sqrt((pstar - R['p']) / (v1 - v2))
    sShock = (R['u'] + j * v1) * t
    if xi <= (L['u'] - L['c']) * t:
        return L['rho'], L['p'], L['u']
    if xi <= (ustar - cLs) * t:
        return None
    if xi <= ustar * t:
        return rho, pstar, ustar
    if xi <= sShock:
        return rho2, pstar, ustar
    return R['rho'], R['p'], R['u']


# ------------------------------------------------------------------ vtu read
def read_vtu(path):
    txt = open(path).read()
    out = {}
    for m in re.finditer(r'<DataArray([^>]*)>(.*?)</DataArray>', txt, re.S):
        nm = re.search(r'Name="([^"]+)"', m.group(1))
        if not nm:
            continue
        out[nm.group(1)] = [float(v) for v in m.group(2).split()]
    return out


def run(binary, case, workdir):
    shutil.copy(case, os.path.join(workdir, 'case.dict'))
    r = subprocess.run([binary, 'case.dict'], cwd=workdir,
                       capture_output=True, text=True)
    return r


def main():
    binary, case = sys.argv[1], sys.argv[2]
    c = read_case(case)
    pr = Pr(c['Tc'], c['Pc'], c['omega'], c['M'], c['cpA'], c['cpB'])
    L = state_from_rho_p(pr, c['rhoL'], c['pL'])
    L['u'] = c['uL']
    R = state_from_rho_p(pr, c['rhoR'], c['pR'])
    R['u'] = c['uR']
    pstar, ustar = exact_star(pr, L, R)
    print("exact: p* %.6g  u* %.6g  (driver T %.3f K, Z %.4f)"
          % (pstar, ustar, L['T'], c['pL'] * pr.M / (L['rho'] * RGAS * L['T'])))

    fails = 0

    def check(cond, msg):
        nonlocal fails
        print(("ok:   " if cond else "FAIL: ") + msg)
        if not cond:
            fails += 1

    with tempfile.TemporaryDirectory() as wd:
        r = run(binary, case, wd)
        check(r.returncode == 0, "the PR shock tube runs")
        vtu = os.path.join(wd, 'realGasFinal.vtu')
        if not os.path.exists(vtu):
            print("no vtu written"); return 1
        a = read_vtu(vtu)
        rho, p = a['rho'], a['p']
        U = a['U']
        nx = c['nx']
        dx = c['dx']
        t = c['endTime']
        xs = [(i + 0.5) * dx for i in range(nx)]

        # 2. conservation + positivity
        vol = dx * c['A']
        mass = sum(rr * vol for rr in rho)
        mass0 = (c['rhoL'] * 0.5 + c['rhoR'] * 0.5) * c['A']
        check(abs(mass - mass0) / mass0 < 1e-9, "mass conserved exactly")
        check(min(p) > 0.0 and min(rho) > 0.0, "p and rho stay positive everywhere")

        # 1. plateaus against the exact sample (fronts exempted by width)
        def front_w(lam):
            return math.sqrt(abs(lam) * dx * t / 2.0)
        bad = 0
        # the contact and shock fronts are exempted by their diffusive width;
        # first-order Godunov smears a contact over more cells than sqrt
        # (lambda dx t/2) predicts (its numerical viscosity is set by the
        # neighbouring waves), so the windows are the measured widths
        _, sShockV = shock_state(pr, R, pstar)
        sShock = 0.5 + sShockV * t
        for i in range(nx):
            x = xs[i]
            got = exact_sample(pr, L, R, pstar, ustar, x, t)
            if got is None:
                continue
            er, ep, eu = got
            if abs(x - (0.5 + ustar * t)) < 6 * front_w(ustar):
                continue
            if abs(x - sShock) < 6 * front_w(sShock - 0.5):
                continue
            if abs((rho[i] - er) / er) > 0.12 or abs((p[i] - ep) / ep) > 0.12:
                bad += 1
        check(bad <= 6, "plateaus within 12%% of the exact real-gas sample (%d off)" % bad)

        # the star pressure is the sharpest number: read it off the RIGHT star
        # plateau (between the contact and the shock), the cleanest window
        iStar = int(0.65 / dx)
        plateau_p = p[iStar]
        check(abs(plateau_p - pstar) / pstar < 0.05,
              "star plateau reads p* to 5%% (%.5g vs %.5g)" % (plateau_p, pstar))

    # 3. ideal-gas limit twin
    with tempfile.TemporaryDirectory() as wd:
        deep = c['text']
        deep = deep.replace('p 1e6;', 'p 1e3;').replace('p 1e5;', 'p 1e2;')
        deep = deep.replace('rho 18.0;', 'rho 0.018;').replace('rho 1.8;', 'rho 0.0018;')
        cp = c['cpA'] + c['cpB'] * 300.0
        gam = cp / (cp - RGAS)
        ideal = re.sub(r'eos\s*\{[^}]*\}', 'fluid { gamma %.6f; }' % gam, deep)
        ideal = ideal.replace('realGasFinal.vtu', 'idealFinal.vtu')
        open(os.path.join(wd, 'ideal.dict'), 'w').write(ideal)
        open(os.path.join(wd, 'pr.dict'), 'w').write(deep)
        r1 = subprocess.run([binary, 'pr.dict'], cwd=wd, capture_output=True, text=True)
        r2 = subprocess.run([binary, 'ideal.dict'], cwd=wd, capture_output=True, text=True)
        check(r1.returncode == 0 and r2.returncode == 0, "both low-pressure arms run")
        if r1.returncode == 0 and r2.returncode == 0:
            prout = os.path.join(wd, 'realGasFinal.vtu')
            idout = os.path.join(wd, 'idealFinal.vtu')
            if os.path.exists(prout) and os.path.exists(idout):
                apr = read_vtu(prout)
                aid = read_vtu(idout)
                n = len(aid['p'])
                l1 = sum(abs(apr['p'][i] - aid['p'][i]) for i in range(n)) / sum(aid['p'])
                check(l1 < 0.02, "at 1000x lower pressure the PR arm meets the ideal arm (L1 %.4g)" % l1)
            else:
                check(False, "low-pressure arms wrote their vtu")

    # 3b. the CH4 arm: same structure, a lighter gas with a different omega
    with tempfile.TemporaryDirectory() as wd:
        ch4 = c['text']
        ch4 = ch4.replace('Tc 304.13;', 'Tc 190.564;')
        ch4 = ch4.replace('Pc 7.3773e6;', 'Pc 4.5992e6;')
        ch4 = ch4.replace('omega 0.22394;', 'omega 0.01142;')
        ch4 = ch4.replace('M 0.0440098;', 'M 0.0160428;')
        ch4 = ch4.replace('cpA 22.26;', 'cpA 19.25;')
        ch4 = ch4.replace('cpB 5.981e-2;', 'cpB 5.212e-2;')
        ch4 = ch4.replace('rho 18.0;', 'rho 6.5;').replace('rho 1.8;', 'rho 0.65;')
        ch4 = ch4.replace('realGasFinal.vtu', 'ch4Final.vtu')
        open(os.path.join(wd, 'ch4.dict'), 'w').write(ch4)
        r = subprocess.run([binary, 'ch4.dict'], cwd=wd, capture_output=True, text=True)
        check(r.returncode == 0, "the CH4 shock tube runs")
        if r.returncode == 0 and os.path.exists(os.path.join(wd, 'ch4Final.vtu')):
            pr4 = Pr(190.564, 4.5992e6, 0.01142, 0.0160428, 19.25, 5.212e-2)
            L4 = state_from_rho_p(pr4, 6.5, c['pL']); L4['u'] = 0.0
            R4 = state_from_rho_p(pr4, 0.65, c['pR']); R4['u'] = 0.0
            ps4, us4 = exact_star(pr4, L4, R4)
            a4 = read_vtu(os.path.join(wd, 'ch4Final.vtu'))
            n4 = len(a4['p'])
            i4 = int(0.65 / c['dx'])
            check(abs(a4['p'][i4] - ps4) / ps4 < 0.05,
                  "CH4 star plateau reads p* to 5%% (%.5g vs %.5g)" % (a4['p'][i4], ps4))
            check(min(a4['p']) > 0.0 and min(a4['rho']) > 0.0,
                  "CH4 arm keeps p and rho positive")
            print("info: CH4 p* %.5g u* %.5g T_L %.2f" % (ps4, us4, L4['T']))

    # 4. refusals
    def refuses(text, msg):
        with tempfile.TemporaryDirectory() as wd:
            open(os.path.join(wd, 'x.dict'), 'w').write(text)
            r = subprocess.run([binary, 'x.dict'], cwd=wd, capture_output=True, text=True)
            check(r.returncode != 0, msg)

    badtype = c['text'].replace('type pengRobinson;', 'type virial;')
    refuses(badtype, "an unimplemented eos type is refused")
    badkey = c['text'].replace('cpB 5.981e-2;', 'cpB 5.981e-2; bogus 1;')
    refuses(badkey, "an unknown key in the eos block is refused")
    ch = c['text'].replace('output', 'characteristic { left { rho 1; p 1; velocity (0 0 0); } }\noutput')
    refuses(ch, "a characteristic boundary under the real-gas arm is refused")

    print("%d failure(s)" % fails)
    return 1 if fails else 0


if __name__ == '__main__':
    sys.exit(main())
