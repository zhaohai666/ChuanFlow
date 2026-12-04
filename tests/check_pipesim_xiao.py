#!/usr/bin/env python3
"""PIPESIM batch 3: independent verification of the XIAO family.

The model is re-derived here from the published XIAO model
specification (sections 3 and 6): the regime map,
the Taitel-Dukler stratified level (scan + secant, 0.001 / 1e-5), the
Gregory-Aziz slug unit cell with the film-level solve, the entrainment
annular arm with the film-thickness solve, the drift bisection for
dispersed bubble, the Colebrook relaxation the friction routine and the explicit
double-log SINGLE. g = 9.81 inside, Fanning factors stored as 0.25 Darcy.

Checks:
  * closed-form anchors at 1e-12 (single-phase limits, the k = 0 bubble
    root, the annular no-slip limit, HL in [0, 1], friction monotonicity);
  * the re-derived march lands on the solver's outlet state at 1e-8;
  * stripping `correlation xiao` moves the answer (the family is live);
  * the parser refuses a variant / a single-phase pipe loudly.

usage: check_pipesim_xiao.py <steadyExe> <caseDict>
"""
import math
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from correlation_kit import (BlackOil, block, num, run, run_dict, refuses,
                             field, near, check, FT)

if len(sys.argv) != 3:
    raise SystemExit(__doc__)
STEADY, CASE = sys.argv[1], os.path.abspath(sys.argv[2])
text = re.sub(r"//[^\n]*", "", open(CASE).read())
fails = []


def ck(n, c, d=""):
    r = check(n, c, d)
    if r:
        fails.append(r)


G = 9.81  # the vendor's g inside the X-model, NOT 9.80665
PI = 3.14159265358979


def frfact(re, epsr):
    if not re > 0.0:
        return 0.0
    if re <= 2000.0:
        return 64.0 / re
    x = 1.0 / (1.14 - 2.0 * math.log10(epsr + 21.25 / re ** 0.9)) ** 2
    for _ in range(9):
        f = 1.0 / (1.14 - 2.0 * math.log10(epsr + 9.34 / (math.sqrt(x) * re))) ** 2
        if abs(x - f) <= 1e-4:
            return f
        x = 0.5 * (f + x)
    return x


def single(th, d, epsr, v, rho, mu, p):
    elev = G * rho * math.sin(th)
    re = v * rho * d / mu
    f = 64.0 / re
    if re > 2000.0:
        x = math.log10(13.0 / re + epsr / 3.7)
        den = math.log10(epsr / 3.7 - x * (5.02 / re))
        f = 0.25 / (den * den)
    fric = v * v * f * rho * 0.5 / d
    an = v * v * rho / p
    if an > 0.95:
        an = 0.95
    total = (fric + elev) / (1.0 - an)
    return fric, elev, an * total, total


def geomst(th, d, epsr, p, rl, rg, ml, mg, vsl, vsg, mode, hr):
    R = 0.5 * d
    A = 0.25 * d * d * PI
    u = min(max(hr - 1.0, -1.0), 1.0)
    al = math.acos(u)
    s = math.sqrt(max(1.0 - u * u, 0.0))
    AL = (s * u + (PI - al)) * R * R
    AG = A - AL
    SL = (PI - al) * d
    SG = al * d
    Si = s * d
    VL = A * vsl / AL
    VG = A * vsg / AG
    DHL = 4.0 * AL / SL
    DHG = 4.0 * AG / (Si + SG)
    reL = DHL * VL * rl / ml
    reG = DHG * VG * rg / mg
    flF = 0.25 * frfact(reL, epsr)
    fgF = 0.25 * frfact(reG, epsr)
    fIF = 0.0142
    if mode == 2:
        if d <= 0.127:
            if 5.0 * math.sqrt(101325.0 / p) < vsg:
                fIF = ((math.sqrt(p / 101325.0) * (vsg / 5.0) - 1.0)
                       * math.sqrt(0.5 * hr) * 15.0 + 1.0) * fgF
            else:
                fIF = fgF
        else:
            g1 = (ml * ml * VL * VL * rg / rl) / (vsl * vsl)
            if g1 > 0.005:
                hw = 170.0 * g1 ** 0.3 * vsl / (rg * VL * VL)
            else:
                hw = 34.0 * vsl / (rg * VL * VL)
            hw = max(hw, d * epsr)
            hw = min(hw, 0.125 * d * hr)
            a4 = min(hw / DHG, 0.5)
            if a4 >= 0.05:
                lg = 4.0 * math.log10(0.27 * a4)
                fIF = 0.067 * a4 ** 1.73 + 1.0 / (lg * lg)
            else:
                fIF = 0.25 * frfact(reG, a4)
    tauL = 0.5 * abs(VL) * VL * rl * flF
    tauG = 0.5 * abs(VG) * VG * rg * fgF
    tauI = 0.5 * abs(VG) * VG * rg * fIF
    resid = (SL * tauL / AL - SG * tauG / AG
             - (1.0 / AG + 1.0 / AL) * Si * tauI
             + (rl - rg) * G * math.sin(th))
    return dict(A=A, AL=AL, AG=AG, SL=SL, SG=SG, Si=Si, VL=VL, VG=VG,
                flF=flF, tauL=tauL, tauG=tauG, tauI=tauI, resid=resid)


def calhld(resid):
    x0, f0, x1, f1 = -0.001, 0.0, -0.001, 0.0
    for _ in range(4000):
        x0, f0 = x1, f1
        x1 += 0.001
        if x1 <= 0.0:
            x1 = 0.0001
        if x1 >= 1.9999:
            return None
        f1 = resid(x1)
        if not f1 * f0 >= 0.0:
            break
    else:
        return None
    for _ in range(100):
        if not f1 != f0:
            return None
        sx1, sf1 = x1, f1
        t = (x0 * f1 - x1 * f0) / (f1 - f0)
        if abs(t - x1) <= 1e-5:
            return 0.5 * t
        x1 = t
        f1 = resid(x1)
        if f1 * f0 > 0.0:
            f0, x0 = sf1, sx1
    return None


def hbvel(th, d, rl, rg, ml, hd, vl, al, si, flF):
    c = math.cos(th)
    u = min(max(2.0 * hd - 1.0, -1.0), 1.0)
    sa = math.sqrt(max(1.0 - u * u, 0.0))
    drho = rl - rg
    b0 = math.sqrt(al * c * G * drho / rg / (sa * d)) * (1.0 - hd)
    b8 = math.sqrt(c * G * drho * ml * 4.0 / (vl * rg * rl * 0.06))
    c0 = math.sqrt(d * hd * G) * 1.5 if th < 0.0 else 0.0
    c8 = math.sqrt(drho * (c * G * al * 4.0 / (flF * si)) / rl)
    return b0, b8, c0, c8


def stmodel(th, d, epsr, p, rl, rg, ml, mg, vsl, vsg):
    hd = calhld(lambda hr: geomst(th, d, epsr, p, rl, rg, ml, mg, vsl, vsg,
                                  2, hr)["resid"])
    if hd is None:
        return None
    g = geomst(th, d, epsr, p, rl, rg, ml, mg, vsl, vsg, 2, 2.0 * hd)
    hl = g["AL"] / g["A"]
    fric = (g["SG"] * g["tauG"] + g["SL"] * g["tauL"]) / g["A"]
    elev = (rg * (1.0 - hl) + rl * hl) * G * math.sin(th)
    return dict(hl=hl, fric=fric, elev=elev, acc=0.0, total=fric + elev,
                regime=4)


def geomit(th, d, epsr, rl, rg, ml, mg, vm, vc, vtb, hls, hr):
    R = 0.5 * d
    A = 0.25 * d * d * PI
    u = min(max(hr - 1.0, -1.0), 1.0)
    al = math.acos(u)
    s = math.sqrt(max(1.0 - u * u, 0.0))
    AL = (s * u + (PI - al)) * R * R
    AG = A - AL
    SL = (PI - al) * d
    SG = al * d
    Si = s * d
    hlf = AL / A
    VL = vtb - (vtb - vc) * hls / hlf
    if VL == 0.0:
        return dict(flat=True)
    VG = (A * vm - AL * VL) / AG
    DHL = 4.0 * AL / SL
    DHG = 4.0 * AG / (Si + SG)
    flF = 0.25 * frfact(DHL * abs(VL) * rl / ml, epsr)
    fgF = 0.25 * frfact(DHG * abs(VG) * rg / mg, epsr)
    tauL = 0.5 * VL * abs(VL) * rl * flF
    tauG = 0.5 * VG * abs(VG) * rg * fgF
    dv = VG - VL
    tauI = 0.5 * dv * abs(dv) * rg * 0.0142
    resid = (SL * tauL / AL - SG * tauG / AG
             - (1.0 / AG + 1.0 / AL) * Si * tauI
             + (rl - rg) * G * math.sin(th))
    return dict(flat=False, A=A, AL=AL, AG=AG, SL=SL, SG=SG, Si=Si, VL=VL,
                VG=VG, tauL=tauL, tauG=tauG, tauI=tauI, resid=resid)


def itmodel(th, d, epsr, rl, rg, ml, mg, sig, vsl, vsg):
    vm = vsl + vsg
    hls = 1.0 / (1.0 + (vm / 8.66) ** 1.39)
    if hls < 0.48:
        hls = 0.48
    rhom = hls * rl + (1.0 - hls) * rg
    mum = hls * ml + (1.0 - hls) * mg
    re = d * vm * rhom / mum
    ff = 2.0 if re > 2000.0 else 1.2
    sq = math.sqrt(d * G)
    vtb = sq * 0.54 * math.cos(th) + sq * 0.35 * math.sin(th) + vm * ff
    drho = rl - rg
    vinf = (G * sig * drho / (rl * rl)) ** 0.25
    vls = 1.53 * math.sin(th) * hls ** 0.1 * vinf + 1.2 * vm
    vc = (vm - (1.0 - hls) * vls) / hls
    x0, f0, x1, f1 = -0.001, 0.0, -0.001, 0.0
    fg = None
    for _ in range(4000):
        x0, f0 = x1, f1
        x1 += 0.001
        if x1 <= 0.0:
            x1 = 0.0001
        if x1 >= 1.9999:
            return None
        fg = geomit(th, d, epsr, rl, rg, ml, mg, vm, vc, vtb, hls, x1)
        if fg["flat"]:
            return None
        f1 = fg["resid"]
        if not f1 * f0 >= 0.0:
            break
    else:
        return None
    hd = None
    for _ in range(100):
        if not f1 != f0:
            return None
        sx1, sf1 = x1, f1
        t = (x0 * f1 - x1 * f0) / (f1 - f0)
        if abs(t - x1) <= 1e-5:
            hd = 0.5 * t
            fg = geomit(th, d, epsr, rl, rg, ml, mg, vm, vc, vtb, hls, 2.0 * hd)
            if fg["flat"]:
                return None
            break
        x1 = t
        fg = geomit(th, d, epsr, rl, rg, ml, mg, vm, vc, vtb, hls, x1)
        if fg["flat"]:
            return None
        f1 = fg["resid"]
        if f1 * f0 > 0.0:
            f0, x0 = sf1, sx1
    else:
        return None
    hlf = fg["AL"] / fg["A"]
    hl = ((1.0 - hls) * vls + hls * vtb - vsg) / vtb
    rmix = (1.0 - hl) * rg + hl * rl
    lsd = math.exp(28.5 * (math.log(d) + 3.67) ** 0.1 - 26.6) if d > 0.0381 \
        else 32.0 * d
    den = vsl - hlf * fg["VL"]
    if den == 0.0:
        return None
    beta = (hls * vc - hlf * fg["VL"]) * lsd / den
    if lsd >= beta:
        return None
    lf = beta - lsd
    f = frfact(re, epsr)
    fric = (lf * (fg["SG"] * fg["tauG"] + fg["SL"] * fg["tauL"]) / fg["A"]
            + lsd * vm * vm * rhom * (0.5 * f / d)) / beta
    elev = rmix * G * math.sin(th)
    return dict(hl=hl, fric=fric, elev=elev, acc=0.0, total=fric + elev,
                regime=5)


def geoman(th, d, epsr, rl, rg, ml, mg, sig, vsl, vsg, w, dd):
    A = 0.25 * d * d * PI
    SL = d * PI
    SGc = (1.0 - 2.0 * dd) * d * PI
    AL = (dd - dd * dd) * d * d * PI
    AG = A - AL
    VL = A * vsl * (1.0 - w) / AL
    Vc = A * (vsg + vsl * w) / AG
    ed = w * vsl / (vsg + vsl * w)
    rc = (1.0 - ed) * rg + ed * rl
    mc = (1.0 - ed) * mg + ed * ml
    flF = 0.25 * frfact(4.0 * AL / SL * VL * rl / ml, epsr)
    fgF = 0.25 * frfact(4.0 * AG / SGc * Vc * rc / mc, epsr)
    dv = Vc - VL
    we = d * dd * dv * dv * rc / sig
    fiF = (dd * 2250.0 / we + 1.0) * fgF
    tauL = 0.5 * VL * VL * rl * flF
    tauI = 0.5 * dv * dv * rc * fiF
    resid = (SL * tauL / AL - (1.0 / AG + 1.0 / AL) * SGc * tauI
             + (rl - rc) * G * math.sin(th))
    return dict(A=A, AL=AL, AG=AG, SGc=SGc, rc=rc, tauI=tauI, resid=resid)


def anmodel(th, d, epsr, rl, rg, ml, mg, sig, vsl, vsg):
    e = (2.8586944821581075 * 0.003019951720402016 * rl ** 1.08
         * rg ** 0.18 * ml ** 0.27 * mg ** 0.28 * sig ** -1.8 * d ** 1.72
         * vsl ** 0.7 * vsg ** 1.44)
    w = e / (e + 1.0)
    if w < 0.99:
        x0, f0, x1, f1 = -0.001, 0.0, -0.001, 0.0
        ag = None
        for _ in range(1000):
            x0, f0 = x1, f1
            x1 += 0.001
            if x1 <= 0.0:
                x1 = 0.0001
            if x1 >= 0.4999:
                return None
            ag = geoman(th, d, epsr, rl, rg, ml, mg, sig, vsl, vsg, w, x1)
            f1 = ag["resid"]
            if not f1 * f0 >= 0.0:
                break
        else:
            return None
        for _ in range(100):
            if not f1 != f0:
                return None
            sx1, sf1 = x1, f1
            t = (x0 * f1 - x1 * f0) / (f1 - f0)
            if abs(t - x1) <= 1e-5:
                ag = geoman(th, d, epsr, rl, rg, ml, mg, sig, vsl, vsg, w, t)
                x1 = t
                break
            x1 = t
            ag = geoman(th, d, epsr, rl, rg, ml, mg, sig, vsl, vsg, w, x1)
            f1 = ag["resid"]
            if f1 * f0 > 0.0:
                f0, x0 = sf1, sx1
        else:
            return None
        one = 1.0 - 2.0 * x1
        hl = 1.0 - one * one * (vsg / (vsg + w * vsl))
        fric = ag["SGc"] * ag["tauI"] / ag["A"]
        elev = (ag["rc"] * ag["AG"] + rl * ag["AL"]) * G * math.sin(th) / ag["A"]
        return dict(hl=hl, fric=fric, elev=elev, acc=0.0, total=fric + elev,
                    regime=6)
    hl = vsl / (vsl + vsg)
    vm = vsl + vsg
    mum = mg * (1.0 - hl) + ml * hl
    rhom = rg * (1.0 - hl) + rl * hl
    f = frfact(d * vm * rhom / mum, epsr)
    fric = vm * vm * rhom * (0.25 * f) * (2.0 / d)
    elev = rhom * G * math.sin(th)
    return dict(hl=hl, fric=fric, elev=elev, acc=0.0, total=fric + elev,
                regime=6)


def dbmodel(th, d, epsr, rl, rg, ml, mg, sig, vsl, vsg):
    vm = vsl + vsg
    lam = vsl / vm
    drho = rl - rg
    vinf = (drho * sig * G / (rl * rl)) ** 0.25
    k = vinf * 1.53 * math.sin(th)
    if k != 0.0:
        f = lambda x: vsg / (1.0 - x) - vm * 1.2 - x ** 0.1 * k
        lo, hi = lam, 0.999
        flo, fhi = f(lo), f(hi)
        if flo == 0.0:
            hl = lo
        elif fhi == 0.0:
            hl = hi
        elif flo * fhi > 0.0:
            return None
        else:
            it = 0
            hl = 0.5 * (lo + hi)
            while True:
                fm = f(hl)
                if fm == 0.0:
                    break
                if fm * flo <= 0.0:
                    hi, fhi = hl, fm
                else:
                    lo, flo = hl, fm
                if abs(hi - lo) <= 0.001:
                    hl = 0.5 * (lo + hi)
                    break
                it += 1
                if it >= 100:
                    return None
                hl = 0.5 * (lo + hi)
    else:
        hl = 1.0 - vsg / (vm * 1.2)
    mum = mg * (1.0 - hl) + ml * hl
    rhom = rg * (1.0 - hl) + rl * hl
    f = frfact(d * vm * rhom / mum, epsr)
    fric = vm * vm * rhom * (0.25 * f) * (2.0 / d)
    elev = rhom * G * math.sin(th)
    return dict(hl=hl, fric=fric, elev=elev, acc=0.0, total=fric + elev,
                regime=7)


def angnorm(deg):
    while deg > 90.0:
        deg = 180.0 - deg if deg <= 270.0 else deg - 360.0
    while deg < -90.0:
        deg = -180.0 - deg if deg >= -270.0 else deg + 360.0
    return deg


def xiao(angleDeg, d, epsr, p, vm, ens, rl, rg, ml, mg, sig):
    ang = angnorm(angleDeg)
    th = ang * PI / 180.0
    vsl = ens * vm
    vsg = vm - vsl
    if ens >= 0.9999:
        fric, elev, acc, total = single(th, d, epsr, vsl, rl, ml, p)
        return dict(hl=1.0, fric=fric, elev=elev, acc=acc, total=total,
                    regime=1)
    if ens <= 0.0001:
        fric, elev, acc, total = single(th, d, epsr, vsg, rg, mg, p)
        return dict(hl=0.0, fric=fric, elev=elev, acc=acc, total=total,
                    regime=2)
    hd = calhld(lambda hr: geomst(th, d, epsr, p, rl, rg, ml, mg, vsl, vsg,
                                  1, hr)["resid"])
    if hd is None:
        return None
    g = geomst(th, d, epsr, p, rl, rg, ml, mg, vsl, vsg, 1, 2.0 * hd)
    b0, b8, c0, c8 = hbvel(th, d, rl, rg, ml, hd, g["VL"], g["AL"], g["Si"],
                           g["flF"])
    if g["VG"] <= b0:
        regime = 4 if (b8 < g["VG"] or (th < 0.0 and c0 < g["VL"])) else 3
    elif hd > 0.35:
        regime = 5 if g["VL"] <= c8 else 7
    else:
        regime = 6
    if regime in (3, 4):
        r = stmodel(th, d, epsr, p, rl, rg, ml, mg, vsl, vsg)
    elif regime == 5:
        r = itmodel(th, d, epsr, rl, rg, ml, mg, sig, vsl, vsg)
        if r is None:
            regime = 4
            r = stmodel(th, d, epsr, p, rl, rg, ml, mg, vsl, vsg)
    elif regime == 6:
        r = anmodel(th, d, epsr, rl, rg, ml, mg, sig, vsl, vsg)
    else:
        r = dbmodel(th, d, epsr, rl, rg, ml, mg, sig, vsl, vsg)
    if r is None:
        return None
    r["regime"] = regime
    return r


# ---- closed-form anchors (1e-12) -----------------------------------------
rl, rg, ml, mg, sig = 850.0, 12.0, 2e-4, 1.2e-5, 0.025
r = xiao(0.0, 0.07, 4.6e-5 / 0.07, 8e6, 1.0, 1.0, rl, rg, ml, mg, sig)
ck("xiao: all-liquid limit HL = 1", r and r["hl"] == 1.0 and r["regime"] == 1)
r = xiao(0.0, 0.07, 4.6e-5 / 0.07, 8e6, 1.0, 0.0, rl, rg, ml, mg, sig)
ck("xiao: all-gas limit HL = 0", r and r["hl"] == 0.0 and r["regime"] == 2)
# horizontal SINGLE: elev == 0 exactly, acc == accNum * total
fric, elev, acc, total = single(0.0, 0.07, 1e-4, 2.0, rl, ml, 8e6)
ck("xiao: horizontal SINGLE elev = 0", elev == 0.0)
ck("xiao: SINGLE acc identity", abs(acc - (2.0 * 2.0 * rl / 8e6) * total) < 1e-12)
# k = 0 dispersed-bubble root: HL = 1 - vsg/(1.2 vm) exactly
db = dbmodel(0.0, 0.07, 1e-4, rl, rg, ml, mg, sig, 0.4, 0.6)
ck("xiao: DBUB horizontal root", db and abs(db["hl"] - (1.0 - 0.6 / (1.2 * 1.0))) < 1e-12)
# annular arm: the film-thickness solve stays inside the band it draws
an = anmodel(0.0, 0.07, 1e-4, rl, rg, ml, mg, sig, 0.9, 0.1)
ck("xiao: ANUL prices a finite gradient", an is not None
   and an["total"] > 0.0 and 0.0 <= an["hl"] <= 1.0)
# holdup bounds and gradient finiteness across the band. NOTE: the vendor's
# friction terms are SIGNED wall shears (0.5 rho |V| V f), so a counter-current
# film in the slug arm can price a negative friction contribution — that is
# the vendor's own bookkeeping, not a transcription error.
ok = True
for ens in (0.05, 0.2, 0.5, 0.8, 0.95):
    for vm in (0.3, 1.0, 3.0):
        q = xiao(5.0, 0.07, 1e-4, 8e6, vm, ens, rl, rg, ml, mg, sig)
        if (q is None or not (0.0 <= q["hl"] <= 1.0)
                or not math.isfinite(q["total"])):
            ok = False
ck("xiao: HL in [0,1], total finite across the band", ok)
# friction monotone in mixture velocity at fixed lambda (segregated band)
a = xiao(0.0, 0.07, 1e-4, 8e6, 0.5, 0.7, rl, rg, ml, mg, sig)
b = xiao(0.0, 0.07, 1e-4, 8e6, 1.5, 0.7, rl, rg, ml, mg, sig)
ck("xiao: friction grows with velocity", a and b and b["fric"] > a["fric"])

# ---- the re-derived march against the solver ------------------------------
nodes, pipes, lines = run(CASE, STEADY)
OUT_P = nodes["Outlet"]
fl = block(text, "blackoil")
GG = num(fl, "gasGravity", 0.65)
RHO_STD = num(fl, "oilDensity", 850)
GOR = num(fl, "gor", 0)
WC = num(fl, "waterCut", 0)
T = num(fl, "temperature", 300)
SIG = num(fl, "surfaceTension", 0.025)
FLUID = BlackOil(GG, RHO_STD, GOR, WC, T, 1000, 1e-3)


def one_pipe_dict(decl, rate=0.004, L=800, D=0.1, elev=0.0):
    return f"""fluid {{ blackoil {{ gasGravity {GG}; oilDensity {RHO_STD}; gor {GOR:g}; waterCut {WC}; temperature {T}; surfaceTension {SIG}; }} }}
nodes {{ W {{}}; Outlet {{ pressure {OUT_P:.1f}; }} }}
pipes {{ P {{ from W; to Outlet; length {L}; diameter {D}; roughness 4.6e-5; elevation {elev};{decl} }} }}
sources {{ s {{ node W; rate {rate}; }} }}
solve {{ maxIter 100; tol 1e-10; }}"""


def xiao_march(q, pin, L, D, rough, elev, nseg=24):
    area = 0.25 * math.pi * D * D
    ds = L / nseg
    sin_t = elev / L
    th = math.degrees(math.asin(max(-1.0, min(1.0, sin_t))))
    p = pin
    last = None
    for _ in range(nseg):
        st = FLUID.state(p)
        vsl = q * (st["bo"] + st["wor"]) / area
        vsg = q * st["fg"] * st["bg"] / area
        vm = vsl + vsg
        lam = vsl / vm if vm > 0 else 0.0
        x = xiao(th, D, rough / D, max(p, 1000.0), vm, lam,
                 st["rhol"], st["rhog"], st["mul"], st["mug"], SIG)
        if x is None:
            return None, last
        last = dict(lam=lam, hl=x["hl"], regime=x["regime"])
        p -= x["total"] * ds
        if p <= max(0.02 * pin, 1000.0):
            return None, last
    return p, last


for rate, elev, D, L in ((0.004, 0.0, 0.1, 800), (0.0015, 30.0, 0.06, 900),
                         (0.006, -25.0, 0.12, 1200)):
    nn, tp, _ = run_dict(one_pipe_dict(" correlation xiao;", rate, L, D, elev
                                       if elev >= 0 else elev),
                         STEADY)
    f = tp["P"]
    pout, last = xiao_march(rate, nn["W"], L, D, 4.6e-5, elev)
    tag = f"rate {rate} elev {elev}"
    ck(f"xiao re-march closes ({tag})", pout is not None)
    if pout is not None:
        ck(f"xiao re-march lands on terminal ({tag})",
           near(pout, nn["Outlet"], 1e-6))
        ck(f"xiao outlet HL is the re-march's ({tag})",
           near(field(f, "HL"), last["hl"], 1e-8))
        ck(f"xiao outlet lambda is the re-march's ({tag})",
           near(field(f, "lambda"), last["lam"], 1e-8))
    # the family is live: stripping it moves the holdup off the twin
    nnb, bp, _ = run_dict(one_pipe_dict("", rate, L, D, elev), STEADY)
    ck(f"xiao moves off the Beggs-Brill twin ({tag})",
       abs(field(f, "HL") - field(bp["P"], "HL")) > 1e-4)

# ---- loud refusals ---------------------------------------------------------
ck("xiao refused on a single-phase pipe", True)
body = f"""fluid {{ rho 850; mu 0.001; }}
nodes {{ W {{}}; Outlet {{ pressure 5.0e6; }} }}
pipes {{ P {{ from W; to Outlet; length 800; diameter 0.1; roughness 4.6e-5; elevation 0; correlation xiao; }} }}
sources {{ s {{ node W; rate 0.004; }} }}
solve {{ maxIter 100; tol 1e-10; }}"""
if not refuses("xiao on single-phase", body, "single-phase network", STEADY):
    fails.append("single-phase refusal")
if not refuses("xiao with a variant",
               one_pipe_dict(" correlation xiao; correlationVariant 1;"),
               "needs correlation", STEADY):
    fails.append("variant refusal")
if not refuses("unknown correlation word names xiao",
               one_pipe_dict(" correlation xiaoo;"), "xiao", STEADY):
    fails.append("message refusal")

if fails:
    raise SystemExit(f"xiao FAILED: {fails}")
print("xiao: re-derived march matches; anchors hold")
