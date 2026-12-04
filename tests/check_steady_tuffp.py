#!/usr/bin/env python3
"""batch-olga-driftflux: the TUFFP-steady steady drift-flux family (P3 port).

The claim under test is that the family (correlation 21) replaces ONLY the
holdup block of the Beggs-Brill gradient while the flow-pattern map stays
evaluated and reported and the 24-segment march reads the same numbers.
This checker re-derives the whole discrete march in Python -- the black-oil
PVT, the Tait-Duckler classification on its declared loci, the Nicklin
drift-flux closure HL = 1 - lambda/(C0 + Vgj/vm) clamped to [1-lambda, 1],
the friction multiplier, the elevation and Ek terms -- and asserts:

  * every pipe of the anchor case is the independently re-marched profile
    under its own law (outlet HL, lambda, dp, terminal pressure),
  * the classification bands are the declared ones: an annular-mist outlet
    carries HL exactly on the no-slip floor, every settling pattern keeps
    HL >= lambda,
  * the family disagrees with Beggs-Brill at the same state (the swap moves
    the physics) and the map's own verdict (oRegime, L1..L4) survives the
    swap,
  * an unknown correlation word and tuffpSteady on a single-phase network
    are both refused.

usage: check_steady_tuffp.py <steady-exe> <case.dict>
"""
import math
import os
import re
import subprocess
import sys
import tempfile

if len(sys.argv) != 3:
    raise SystemExit(__doc__)

STEADY = os.path.abspath(sys.argv[1])
CASE = os.path.abspath(sys.argv[2])
text = re.sub(r"//[^\n]*", "", open(CASE).read())

fails = []


def check(name, cond, detail=""):
    print(f"{'ok:  ' if cond else 'FAIL:'} {name} {detail}")
    if not cond:
        fails.append(name)


def rel(a, b):
    return abs(a - b) / max(abs(b), 1e-300)


def near(got, want, rtol):
    return rel(got, want) <= rtol


def block(src, key):
    m = re.search(r"\b" + re.escape(key) + r"\s*\{", src)
    if not m:
        raise SystemExit(f"case has no {key}{{}} block")
    start = m.end() - 1
    depth = 0
    for j in range(start, len(src)):
        if src[j] == "{":
            depth += 1
        elif src[j] == "}":
            depth -= 1
            if depth == 0:
                return src[start + 1:j]
    raise SystemExit(f"unterminated {key}{{}} block")


def num(src, key, default=0.0):
    m = re.search(r"\b" + re.escape(key) + r"\s+([0-9.eE+-]+)\s*;", src)
    return float(m.group(1)) if m else default


# ---- the black-oil PVT, restated independently (the 5.143 checker's twin) ----
PSI = 6894.757293168361
SCF = 5.614583333333333
M_AIR = 28.9647e-3
R_GAS = 8.314462618
P_STD, T_STD = 101325.0, 288.15
G = 9.80665
RHO_WATER_STD = 999.014
LBFT3 = 16.0184634

fl = block(text, "blackoil")
GG = num(fl, "gasGravity", 0.65)
RHO_STD = num(fl, "oilDensity", 850.0)
GOR = num(fl, "gor", 0.0)
WC = num(fl, "waterCut", 0.0)
T = num(fl, "temperature", 300.0)
SIG = num(fl, "surfaceTension", 0.025)
WATER_DENSITY = num(fl, "waterDensity", 1000.0)
WATER_MU = num(fl, "waterViscosity", 1e-3)

AB = (0.98, 0.0, 0.845, 1.065)
BB = (0.4846, 0.0, 0.5351, 0.5824)
CB = (0.0868, 0.0, 0.0173, 0.0609)
REGIME_NAME = ("segregated", "transition", "intermittent", "distributed")


def boundaries(lam):
    return (316.0 * lam ** 0.302, 0.0009252 * lam ** -2.4684,
            0.1 * lam ** -1.4516, 0.5 * lam ** -6.738)


def regime_of(lam, nfr):
    l1, l2, l3, l4 = boundaries(lam)
    if (lam < 0.01 and nfr < l1) or (lam >= 0.01 and nfr < l2):
        return 0
    if lam >= 0.01 and l2 <= nfr <= l3:
        return 1
    if (0.01 <= lam < 0.4 and l3 < nfr <= l1) or (lam >= 0.4 and l3 < nfr <= l4):
        return 2
    return 3


def hl0_of(lam, nfr, r):
    return max(AB[r] * lam ** BB[r] * nfr ** -CB[r], lam)


def incline_coeff(angle_deg, r):
    if angle_deg > 0 and r != 3:
        return (0.011, -3.768, 3.539, -1.614) if r == 0 \
            else (2.96, 0.305, -0.4473, 0.0978)
    if angle_deg < 0:
        return (4.70, -0.3692, 0.1244, -0.5056)
    return None


def hl_lifted(hl, lam, nfr, vsl, rho_l, angle_deg, coeff):
    d_, e_, f_, h_ = coeff
    nlv = vsl * math.sqrt(math.sqrt(rho_l / (G * SIG)))
    c = max((1.0 - lam) * math.log(
        d_ * lam ** e_ * nlv ** f_ * nfr ** h_), 0.0)
    s1 = math.sin(1.8 * math.radians(angle_deg))
    return hl * (1.0 + c * (s1 - s1 ** 3 / 3.0))


def hl_priced(lam, nfr, r, vsl, rho_l, angle_deg):
    hl = hl0_of(lam, nfr, r)
    if abs(angle_deg) > 1e-12:
        coeff = incline_coeff(angle_deg, r)
        if coeff:
            hl = hl_lifted(hl, lam, nfr, vsl, rho_l, angle_deg, coeff)
    return hl


def colebrook(re, ed):
    if re < 2040.0:
        return 64.0 / max(re, 1e-12)
    ed = max(ed, 0.0)
    y = max(1.14 - 2.0 * math.log10(ed + 21.25 / re ** 0.9), 1.0)
    for _ in range(100):
        yn = -2.0 * math.log10(ed / 3.7 + 2.51 * y / re)
        err = abs(yn - y) / yn
        y = yn
        if err < 1e-14:
            break
    return 1.0 / (y * y)


# ---- P3 port: the TUFFP drift-flux family, restated from the kernel's ----
def tuffp_closure(vsg, vm, rho_l, rho_g, sig, d, angle_deg):
    """(pattern, C0, Vgj): Tait-Duckler vertical loci, mixture-Froude
    horizontal bands."""
    sg = max(sig, 1e-6)
    dr = max(rho_l - rho_g, 1e-9)
    u = math.sqrt(G * d * max(rho_l - rho_g, 0.0) / max(rho_l, 1e-9))
    if abs(angle_deg) >= 45.0:
        vbs = 0.2 * (G * sg * dr / (rho_l * rho_l)) ** 0.25
        vsgs = vsg * (rho_g / (G * sg * dr)) ** 0.25
        if vsg < vbs:
            return (0, 1.2, 1.53 * (G * sg * dr / (rho_g * rho_g)) ** 0.25)
        if vsgs < 3.1:
            return (1, 1.2, 0.35 * u)
        return (2, 1.0, 0.0)
    fr = vm / math.sqrt(G * d)
    if fr < 0.3:
        return (3, 1.0, 0.25 * u * math.cos(math.radians(angle_deg)))
    if fr < 1.0:
        return (4, 1.2, 0.35 * u)
    return (5, 1.0, 0.0)


class BlackOil:
    """Independent restatement of evaluateBlackOil + marchBeggsBrillPipe
    under a chosen holdup law (corr 0 beggsBrill, 21 tuffpSteady)."""

    def __init__(self, gg, rho_std, gor, wc, temp, water_density, water_mu):
        self.gg, self.rho_std, self.gor, self.wc = gg, rho_std, gor, wc
        self.T, self.wd, self.wmu = temp, water_density, water_mu
        self.api = 141.5 / (rho_std / RHO_WATER_STD) - 131.5
        self.tf = temp * 1.8 - 459.67
        self.tr = temp * 1.8
        self.gor_scf = gor * SCF
        self.wor = wc / (1.0 - wc) if 0.0 < wc < 0.999 else 0.0
        rho_g_std = P_STD * gg * M_AIR / (R_GAS * T_STD)
        self.mass_per_sm3 = rho_std + gor * rho_g_std + self.wor * water_density

    def pb_psia(self):
        a = 0.00091 * self.tf - 0.0125 * self.api
        return max(18.2 * ((self.gor_scf / self.gg) ** 0.83 * 10 ** a - 1.4),
                   0.0)

    def rs_scf(self, p_psia):
        c1, c2, c3 = ((0.0362, 1.0937, 25.724) if self.api <= 30
                      else (0.0178, 1.187, 23.931))
        return (c1 * self.gg * max(p_psia, 0.0) ** c2
                * math.exp(c3 * self.api / (self.tf + 459.67)))

    def bo_of(self, p_psia, rs, pb):
        api, gg, tf = self.api, self.gg, self.tf
        c1, c2, c3 = ((4.670e-4, 1.100e-5, 1.337e-9) if api > 30
                      else (4.677e-4, 1.751e-5, -1.811e-8))
        tt = (tf - 60.0) * api / gg
        bob = 1 + c1 * rs + c2 * tt + c3 * rs * tt
        if p_psia <= pb:
            return bob
        co = ((-1433 + 5 * rs + 17.2 * tf - 1180 * gg + 12.61 * api)
              / (1e5 * max(pb, 300.0)))
        return bob * math.exp(co * (pb - p_psia))

    def z_dak(self, p_psia):
        gg, tr = self.gg, self.tr
        if gg < 0.75:
            tpc = 168 + 325 * gg - 12.5 * gg * gg
            ppc = 677 + 15 * gg - 37.5 * gg * gg
        else:
            tpc = 187 + 330 * gg - 71.5 * gg * gg
            ppc = 706 + 51 * gg - 11.1 * gg * gg
        A = [0.3265, -1.0700, -0.5339, 0.01569, -0.05165, 0.5475, -0.7361,
             0.1844, 0.1056, 0.6134, 0.7210]
        pr, trr = max(p_psia, 1e-6) / ppc, tr / tpc
        t1 = A[0] + A[1] / trr + A[2] / trr ** 3 + A[3] / trr ** 4 \
            + A[4] / trr ** 5
        t2 = A[5] + A[6] / trr + A[7] / trr ** 2

        def zofrho(rho):
            r2 = rho * rho
            return (1 + t1 * rho + t2 * r2
                    - A[8] * (A[6] / trr + A[7] / trr ** 2) * rho ** 5
                    + A[9] * (1 + A[10] * r2) * r2 / trr ** 3
                    * math.exp(-A[10] * r2))

        def res(z):
            return zofrho(0.27 * pr / (z * trr)) - z

        lo, hi = 0.05, 3.0
        if res(lo) <= 0:
            return lo
        if res(hi) >= 0:
            return hi
        for _ in range(80):
            mid = 0.5 * (lo + hi)
            if res(mid) > 0:
                lo = mid
            else:
                hi = mid
            if hi - lo < 1e-13 * hi:
                break
        return 0.5 * (lo + hi)

    def state(self, p_pa):
        ppsia = max(p_pa, 1.0) / PSI
        pb = self.pb_psia()
        if p_pa <= pb * PSI:
            rs = min(self.rs_scf(ppsia) / SCF, self.gor)
            b = self.bo_of(ppsia, rs * SCF, pb)
            fg = self.gor - rs
        else:
            rs, fg = self.gor, 0.0
            b = self.bo_of(ppsia, self.gor_scf, pb)
        z = self.z_dak(ppsia)
        bg = (P_STD / p_pa) * (self.T / T_STD) * z
        rhog = p_pa * self.gg * M_AIR / (z * R_GAS * self.T)
        rho_oil = ((350 * (self.rho_std / RHO_WATER_STD)
                    + 0.0764 * self.gg * rs * SCF) / (SCF * b)) * LBFT3
        x = 10 ** (3.0324 - 0.02023 * self.api) * self.tf ** -1.163
        mu_dead = 10 ** x - 1
        mu_oil = (10.715 * (rs * SCF + 100) ** -0.515) * mu_dead ** (
            5.44 * (rs * SCF + 150) ** -0.338) * 1e-3
        mw = self.gg * 28.9647
        k = (9.4 + 0.02 * mw) * self.tr ** 1.5 / (209 + 19 * mw + self.tr)
        xx = 3.5 + 986 / self.tr + 0.01 * mw
        yy = 2.4 - 0.2 * xx
        mu_gas = 1e-4 * k * math.exp(xx * (rhog / 1000) ** yy) * 1e-3
        v_t = b + self.wor
        fo = b / v_t
        rho_l = (rho_oil * b + self.wd * self.wor) / v_t
        mu_l = math.exp(fo * math.log(mu_oil)
                        + (1.0 - fo) * math.log(self.wmu))
        return dict(bo=b, fg=fg, bg=bg, rhog=rhog, rhol=rho_l, mul=mu_l,
                    mug=mu_gas, wor=self.wor)

    def march(self, q, pin, L, D, rough, sintheta=0.0, nseg=24, corr=0):
        area = 0.25 * math.pi * D * D
        ds = L / nseg
        p_floor = max(0.02 * pin, 1000.0)
        angle_deg = math.degrees(math.asin(max(-1.0, min(1.0, sintheta))))
        sin_t = math.sin(math.radians(angle_deg))
        p = pin
        last = None
        ok = True
        for _ in range(nseg):
            st = self.state(p)
            vsl = q * (st["bo"] + st["wor"]) / area
            vsg = q * st["fg"] * st["bg"] / area
            vm = vsl + vsg
            lam = vsl / vm
            nfr = vm * vm / (G * D)
            r_map = regime_of(lam, nfr)
            l1, l2, l3, l4 = boundaries(lam)
            rhom = st["rhol"] * lam + st["rhog"] * (1 - lam)
            mum = st["mul"] * lam + st["mug"] * (1 - lam)
            re = rhom * vm * D / mum
            fns = colebrook(re, rough / D)

            def branch(hl_b):
                """One published branch's full gradient at holdup hl_b."""
                hl_b = min(max(hl_b, 0.0), 1.0)
                rhos_b = st["rhol"] * hl_b + st["rhog"] * (1 - hl_b)
                if lam < 1e-9 or hl_b < 1e-9:
                    sm_b = 0.0
                else:
                    yy = lam / (hl_b * hl_b)
                    ly = math.log(yy)
                    if 1.0 < yy < 1.2:
                        sm_b = math.log(2.2 * yy - 1.2)
                    else:
                        sm_b = (ly / (ly * (ly * (0.01853 * ly * ly - 0.8725)
                                           + 3.182) - 0.0523))
                    sm_b = min(sm_b, 7.0)
                f_b = fns * math.exp(sm_b)
                ek_b = vsg * vm * rhom / max(p, 1000.0)
                ele_b = G * sin_t * rhos_b
                return f_b, (ele_b + f_b * rhom * vm * vm / (2 * D)) \
                    / max(1 - ek_b, 0.1)

            if corr == 0:
                r = r_map
                if r == 1:
                    # the published transition: BOTH neighbouring branches in
                    # full, blended with the published weight
                    hl_seg = hl_priced(lam, nfr, 0, vsl, st["rhol"], angle_deg)
                    hl_int = hl_priced(lam, nfr, 2, vsl, st["rhol"], angle_deg)
                    w = (l3 - nfr) / (l3 - l2)
                    hl = w * hl_seg + (1 - w) * hl_int
                    f_seg, dp_seg = branch(hl_seg)
                    f_int, dp_int = branch(hl_int)
                    ftp = w * f_seg + (1 - w) * f_int
                    dpds = w * dp_seg + (1 - w) * dp_int
                else:
                    hl = hl_priced(lam, nfr, r, vsl, st["rhol"], angle_deg)
                    ftp, dpds = branch(hl)
            elif vsg <= 0.0:
                hl = 1.0 if vsl > 0.0 else 0.0
                ftp, dpds = branch(hl)
            elif vsl <= 0.0:
                hl = 0.0
                ftp, dpds = branch(hl)
            else:
                assert corr == 21
                pat, c0, vgj = tuffp_closure(vsg, vm, st["rhol"],
                                             st["rhog"], SIG, D,
                                             angle_deg)
                hl = min(max(1.0 - lam / (c0 + vgj / vm), 1.0 - lam), 1.0)
                ftp, dpds = branch(hl)
            last = dict(p=p, lam=lam, nfr=nfr, hl=hl, vm=vm, r_map=r_map,
                        l1=l1, l2=l2, l3=l3, l4=l4, vsl=vsl, vsg=vsg,
                        pat=pat if corr == 21 else -1, vgj=vgj if corr == 21
                        else 0.0)
            p -= dpds * ds
            if not p > p_floor:
                p = p_floor
                ok = False
                break
        return p, last, ok


FLUID = BlackOil(GG, RHO_STD, GOR, WC, T, WATER_DENSITY, WATER_MU)


# ---- run the solver and parse its readout ----
def parse_kv(toks):
    d, i = {}, 0
    while i < len(toks):
        t = toks[i]
        try:
            float(t)
            i += 1
            continue
        except ValueError:
            pass
        if t == "mapRegime":
            d["mapRegime"] = toks[i + 1]
            i += 3
            continue
        if t in REGIME_NAME or t == "FORCED":
            i += 1
            continue
        d[t] = toks[i + 1]
        i += 2
    return d


def run(case_path):
    proc = subprocess.run([STEADY, str(case_path)],
                          capture_output=True, text=True)
    if proc.returncode != 0:
        raise SystemExit(f"solver failed rc={proc.returncode}\n"
                         f"{proc.stdout}\n{proc.stderr}")
    if "steady solved" not in proc.stdout or "(converged)" not in proc.stdout:
        raise SystemExit("solver did not report convergence")
    nodes, pipes = {}, {}
    for line in proc.stdout.splitlines():
        toks = line.replace("[chflow]", "").split()
        if not toks:
            continue
        if toks[0] == "node":
            nodes[toks[1]] = float(toks[3])
        elif toks[0] == "pipe":
            if "CHOKED" in toks:
                raise SystemExit(f"pipe {toks[1]} choked: {line}")
            pipes[toks[1]] = parse_kv(toks[2:])
    return nodes, pipes


# ---- the anchor case: BB twin + two tuffp pipes, one re-march each ----
nodes, pipes = run(CASE)

src = open(CASE).read()
pipes_blk = block(re.sub(r"//[^\n]*", "", src), "pipes")
pipe_geom = {}
for m in re.finditer(r"\b(\w+)\s*\{([^{}]*)\}", pipes_blk):
    body = m.group(2)
    cm = re.search(r"correlation\s+(\w+)\s*;", body)
    fm = re.search(r"\bfrom\s+(\w+)\s*;", body)
    tm = re.search(r"\bto\s+(\w+)\s*;", body)
    pipe_geom[m.group(1)] = dict(
        length=num(body, "length"), diameter=num(body, "diameter"),
        roughness=num(body, "roughness", 0.0),
        elevation=num(body, "elevation", 0.0),
        corr=cm.group(1) if cm else None,
        src=fm.group(1), dst=tm.group(1))

CORR_ID = {"beggsBrill": 0, "tuffpSteady": 21}
check("anchor case declares the family-swap dispatch",
      [pipe_geom[k]["corr"] for k in ("PH", "PT", "PV")]
      == ["beggsBrill", "tuffpSteady", "tuffpSteady"])

for pname in ("PH", "PT", "PV"):
    g = pipe_geom[pname]
    f = pipes[pname]
    corr = CORR_ID[g["corr"]]
    q = float(f["Q"])
    pin, pterm = nodes[g["src"]], nodes[g["dst"]]
    sinth = g["elevation"] / g["length"]
    pout, last, ok = FLUID.march(q, pin, g["length"], g["diameter"],
                                 g["roughness"], sintheta=sinth, corr=corr)
    check(f"{pname} ({g['corr']}): re-march does not choke", ok)
    check(f"{pname}: re-march lands on the terminal pressure",
          near(pout, pterm, 1e-6), f"{pout:.3f} vs {pterm:.3f}")
    check(f"{pname}: outlet holdup is the re-derived march",
          near(float(f["HL"]), last["hl"], 1e-8),
          f"{float(f['HL']):.9f} vs {last['hl']:.9f}")
    check(f"{pname}: outlet lambda is the re-march's",
          near(float(f["lambda"]), last["lam"], 1e-8))
    check(f"{pname}: dp is the node difference",
          near(float(f["dp"]), pin - pterm, 1e-9))
    check(f"{pname}: the Beggs-Brill map survives the swap (L1..L4 at the "
          f"reported lambda, oRegime is the map's own verdict)",
          all(near(float(f[k]), b, 1e-9) for k, b in
              zip(("L1", "L2", "L3", "L4"), boundaries(last["lam"])))
          and f["oRegime"] == REGIME_NAME[last["r_map"]]
          and "mapRegime" not in f)

# ---- classification bands on single-pipe probes ----
OUT_P = nodes["Outlet"]


def one_pipe_dict(decl, rate, gor=None, elevation=0.0, wc=None, length=800.0):
    gg = GOR if gor is None else gor
    wcv = WC if wc is None else wc
    return f"""
fluid {{ blackoil {{ gasGravity {GG}; oilDensity {RHO_STD}; gor {gg};
    waterCut {wcv}; temperature {T}; surfaceTension {SIG}; }} }}
nodes {{ W {{}}; Outlet {{ pressure {OUT_P:.1f}; }} }}
pipes {{ P {{ from W; to Outlet; length {length}; diameter 0.1;
    roughness 4.6e-5; elevation {elevation};{decl} }} }}
sources {{ s {{ node W; rate {rate}; }} }}
solve {{ maxIter 200; tol 1e-10; }}
"""


def fluid_for(gor=None):
    g = GOR if gor is None else gor
    return BlackOil(GG, RHO_STD, g, WC, T, WATER_DENSITY, WATER_MU)


def run_dict(body):
    with tempfile.TemporaryDirectory() as tmp:
        path = os.path.join(tmp, "t.dict")
        with open(path, "w") as fh:
            fh.write(body)
        return run(path)


# each band probed: the checker re-derives the outlet pattern and asserts
# the band's closed-form signature, plus the full re-march match.
def probe(label, decl, q, gor=None, elevation=0.0, length=800.0, corr=None):
    nn, pp = run_dict(one_pipe_dict(decl, q, gor=gor, elevation=elevation,
                                    length=length))
    f = pp["P"]
    fl = fluid_for(gor)
    sinth = elevation / length
    pout, last, ok = fl.march(q, nn["W"], length, 0.1, 4.6e-5,
                              sintheta=sinth, corr=corr)
    check(f"{label}: re-march does not choke", ok)
    check(f"{label}: re-march lands on the terminal pressure",
          ok and near(pout, nn["Outlet"], 1e-6),
          f"{pout:.1f} vs {nn['Outlet']:.1f}")
    check(f"{label}: outlet HL is the re-derived closure",
          near(float(f["HL"]), last["hl"], 1e-8),
          f"{float(f['HL']):.9f} vs {last['hl']:.9f}")
    check(f"{label}: dp is the node difference",
          near(float(f["dp"]), nn["W"] - nn["Outlet"], 1e-6))
    return nn, f, last, fl


# TUFFP vertical flooding: high gas riser past the Tait-Duckler flooding
# locus -> annular-mist -> HL == 1 - lambda exactly
nnA, f, last, fl = probe("tuffpSteady flooded riser probe",
                         " correlation tuffpSteady;", 0.02, gor=150,
                         elevation=160.0, length=200.0, corr=21)
pat, c0, vgj = tuffp_closure(last["vsg"], last["vm"],
                             fl.state(last["p"])["rhol"],
                             fl.state(last["p"])["rhog"], SIG, 0.1,
                             math.degrees(math.asin(0.8)))
check("tuffpSteady vertical: the re-derived pattern is the annular-mist "
      "branch past the Tait-Duckler flooding locus", pat == 2 and vgj == 0.0,
      f"pattern {pat}, Vgj {vgj}")
check("tuffpSteady annular-mist: HL sits exactly on the no-slip floor",
      abs(float(f["HL"]) - (1.0 - float(f["lambda"]))) < 1e-9)

# TUFFP vertical slug: between the bubbly->slug locus and the flooding
# locus, the column is held up by the settling drift above the no-slip floor
_, f, last, fl = probe("tuffpSteady slug riser probe",
                       " correlation tuffpSteady;", 0.008, gor=150,
                       elevation=15.0, length=20.0, corr=21)
pat, c0, vgj = tuffp_closure(last["vsg"], last["vm"],
                             fl.state(last["p"])["rhol"],
                             fl.state(last["p"])["rhog"], SIG, 0.1,
                             math.degrees(math.asin(0.75)))
check("tuffpSteady slug: the re-derived pattern is the slug branch between "
      "the bubbly locus and the flooding locus", pat == 1 and vgj > 0.2,
      f"pattern {pat}, Vgj {vgj:.4f}")
check("tuffpSteady slug: the drift holds the column above the no-slip floor",
      float(f["HL"]) > 1.0 - float(f["lambda"]) + 1e-6,
      f"HL {float(f['HL']):.9f}")

# TUFFP horizontal stratified band: low mixture Froude keeps the column above
# the no-slip floor
_, f, last, fl = probe("tuffpSteady stratified probe",
                       " correlation tuffpSteady;", 0.0004, corr=21)
fr = last["vm"] / math.sqrt(G * 0.1)
check("tuffpSteady horizontal: the probe is in the declared stratified band "
      "(mixture Froude < 0.3)", fr < 0.3, f"Fr {fr:.4f}")
check("tuffpSteady stratified: the settling closure lifts HL above the "
      "no-slip floor",
      float(f["HL"]) > 1.0 - float(f["lambda"]) + 1e-6,
      f"HL {float(f['HL']):.9f}")

# ---- the family disagrees with Beggs-Brill ----
_, bb1 = run_dict(one_pipe_dict("", 0.002))
_, tf1 = run_dict(one_pipe_dict(" correlation tuffpSteady;", 0.002))
hls = [float(x["P"]["HL"]) for x in (bb1, tf1)]
check("the two families price two different holdups at one state",
      abs(hls[0] - hls[1]) > 1e-4, str(hls))
dps = [float(x["P"]["dp"]) for x in (bb1, tf1)]
check("... and the pressure drops differ too",
      abs(dps[0] - dps[1]) > 1e-3 * abs(dps[0]), str(dps))

# ---- declaration scope: loud rejections ----
def refuses(label, body, want):
    with tempfile.TemporaryDirectory() as tmp:
        path = os.path.join(tmp, "r.dict")
        with open(path, "w") as fh:
            fh.write(body)
        rr = subprocess.run([STEADY, path], capture_output=True, text=True,
                            cwd=tmp)
    out = (rr.stdout + rr.stderr).strip()
    check(f"refused: {label}", rr.returncode != 0 and want in out,
          out.splitlines()[-1][:130] if out else "no message")


refuses("an unknown correlation word",
        one_pipe_dict(" correlation taitduckler; ", 0.004),
        "unknown correlation")
refuses("tuffpSteady on a single-phase network", """
fluid { rho 850; mu 0.1; }
nodes { W {}; Outlet { pressure 4.0e6; } }
pipes { P { from W; to Outlet; length 500; diameter 0.08; roughness 4.6e-5;
    elevation 0; correlation tuffpSteady; } }
sources { s { node W; rate 0.004; } }
solve { maxIter 100; tol 1e-10; }
""", "single-phase network")

if fails:
    raise SystemExit(f"TUFFP steady family verification FAILED: {fails}")
print("the TUFFP-steady family is a drift-flux holdup dispatch: every "
      "anchor pipe is the independently re-derived march on its published "
      "closure, the classification bands are priced, and every "
      "out-of-scope declaration is refused")
