"""5.263..5.271 (batch I3): the shared machinery for the new correlation
checkers. Each checker imports this module, defines its own holdup / friction
law as a Python callable, and the kit's march drives it exactly the way the
C++ march does. The BlackOil PVT, the Colebrook friction and the flow-pattern
map are the same restatements the shipped checkers already carry; the only
new surface is the `hl_fn` / `friction_fn` hooks that let each checker plug
its own law into the march without re-deriving the whole 24-segment chain.

The contract is the same as the shipped check_steady_correlations.py:
  * the kit's march is an independent restatement of marchBeggsBrillPipe,
  * each checker re-derives its own law from the published sources,
  * the solver's reported outlet state is compared to the re-derived march
    at 1e-8 (the march is 24 segments, each segment's HL is the Python law's
    answer at that segment's state),
  * closed-form anchors are pinned at 1e-12 where the law has a closed form.
"""
import math
import os
import re
import subprocess
import tempfile

G = 9.80665
PSI = 6894.757293168361
SCF = 5.614583333333333
M_AIR = 28.9647e-3
R_GAS = 8.314462618
P_STD, T_STD = 101325.0, 288.15
RHO_WATER_STD = 999.014
LBFT3 = 16.0184634
FT = 3.28083989501312

REGIME_NAME = ("segregated", "transition", "intermittent", "distributed")
AB = (0.98, 0.0, 0.845, 1.065)
BB = (0.4846, 0.0, 0.5351, 0.5824)
CB = (0.0868, 0.0, 0.0173, 0.0609)


def check(name, cond, detail=""):
    print(f"{'ok:  ' if cond else 'FAIL:'} {name} {detail}")
    return name if not cond else None


def rel(a, b):
    return abs(a - b) / max(abs(b), 1e-300)


def near(a, b, rtol):
    return rel(a, b) <= rtol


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


def bo_vb(p_psia, rs_scf, pb_psia, gg, api, tf):
    c1, c2, c3 = ((4.670e-4, 1.100e-5, 1.337e-9) if api > 30
                  else (4.677e-4, 1.751e-5, -1.811e-8))
    tt = (tf - 60.0) * api / gg
    bob = 1 + c1 * rs_scf + c2 * tt + c3 * rs_scf * tt
    if p_psia <= pb_psia:
        return bob
    co = (-1433 + 5 * rs_scf + 17.2 * tf - 1180 * gg + 12.61 * api) / (1e5 * p_psia)
    return bob * math.exp(co * (pb_psia - p_psia))


class BlackOil:
    """Independent restatement of evaluateBlackOil + marchBeggsBrillPipe."""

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
        return bo_vb(p_psia, rs, pb, self.gg, self.api, self.tf)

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
        t1 = A[0] + A[1] / trr + A[2] / trr ** 3 + A[3] / trr ** 4 + A[4] / trr ** 5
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
        mu_l = math.exp(fo * math.log(mu_oil) + (1.0 - fo) * math.log(self.wmu))
        return dict(bo=b, fg=fg, bg=bg, rhog=rhog, rhol=rho_l, mul=mu_l,
                    mug=mu_gas, wor=self.wor)

    def march(self, q, pin, L, D, rough, sintheta=0.0, forced=-1, nseg=24,
              hl_fn=None, friction_fn=None, corr=0):
        """Generalized march. hl_fn(lam, vsl, vsg, st, D, rough, p, sin_t,
        angle_deg, r_map, l1..l4, w) -> hl. friction_fn(same) -> friction
        (the two-phase frictional gradient Pa/m, replacing the S(y) branch).
        When both are None, the march is the shipped Beggs-Brill path."""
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
            r = r_map if forced < 0 else forced
            l1, l2, l3, l4 = boundaries(lam)
            w = (l3 - nfr) / (l3 - l2) if r_map == 1 else 0.0
            rhom = st["rhol"] * lam + st["rhog"] * (1 - lam)
            mum = st["mul"] * lam + st["mug"] * (1 - lam)
            re = rhom * vm * D / mum
            fns = colebrook(re, rough / D)

            def branch(hl_b):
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
                        sm_b = ly / (ly * (ly * (0.01853 * ly * ly - 0.8725)
                                           + 3.182) - 0.0523)
                    sm_b = min(sm_b, 7.0)
                f_b = fns * math.exp(sm_b)
                ek_b = vsg * vm * rhom / max(p, 1000.0)
                ele_b = G * sin_t * rhos_b
                return f_b, (ele_b + f_b * rhom * vm * vm / (2 * D)) \
                    / max(1 - ek_b, 0.1)

            if friction_fn is not None:
                friction = friction_fn(lam, vsl, vsg, st, D, rough, p, sin_t,
                                       angle_deg, r_map, l1, l2, l3, l4, w)
                ek = vsg * vm * rhom / max(p, 1000.0)
                ele = G * sin_t * rhom
                dpds = (ele + friction) / max(1 - ek, 0.1)
                ftp = (friction * 2.0 * D / (rhom * vm * vm)
                       if rhom > 0.0 and vm > 0.0 else 0.0)
                hl = lam
            elif hl_fn is not None:
                hl = hl_fn(lam, vsl, vsg, st, D, rough, p, sin_t, angle_deg,
                           r_map, l1, l2, l3, l4, w)
                hl = min(max(hl, 0.0), 1.0)
                ftp, dpds = branch(hl)
            else:
                raise ValueError("march needs either hl_fn or friction_fn")
            last = dict(p=p, lam=lam, nfr=nfr, r=r, r_map=r_map, hl=hl, vm=vm,
                        l1=l1, l2=l2, l3=l3, l4=l4)
            p -= dpds * ds
            if not p > p_floor:
                p = p_floor
                ok = False
                break
        return p, last, ok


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


def word(src, key):
    m = re.search(r"\b" + re.escape(key) + r"\s+(\w+)\s*;", src)
    return m.group(1) if m else None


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


def run(case_path, exe):
    proc = subprocess.run([exe, str(case_path)],
                          capture_output=True, text=True)
    if proc.returncode != 0:
        raise SystemExit(f"solver failed rc={proc.returncode}\n{proc.stdout}\n{proc.stderr}")
    if "steady solved" not in proc.stdout or "(converged)" not in proc.stdout:
        raise SystemExit("solver did not report convergence")
    nodes, pipes, lines = {}, {}, {}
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
            lines[toks[1]] = " ".join(toks)
    return nodes, pipes, lines


def run_dict(body, exe):
    with tempfile.TemporaryDirectory() as tmp:
        path = os.path.join(tmp, "t.dict")
        with open(path, "w") as fh:
            fh.write(body)
        return run(path, exe)


def run_stdout(body, exe):
    with tempfile.TemporaryDirectory() as tmp:
        path = os.path.join(tmp, "t.dict")
        with open(path, "w") as fh:
            fh.write(body)
        proc = subprocess.run([exe, path], capture_output=True, text=True,
                              cwd=tmp)
    if proc.returncode != 0:
        raise SystemExit(f"solver failed\n{proc.stdout}\n{proc.stderr}")
    return proc.stdout


def refuses(label, body, want, exe):
    with tempfile.TemporaryDirectory() as tmp:
        path = os.path.join(tmp, "r.dict")
        with open(path, "w") as fh:
            fh.write(body)
        rr = subprocess.run([exe, path], capture_output=True, text=True,
                            cwd=tmp)
    out = (rr.stdout + rr.stderr).strip()
    ok = rr.returncode != 0 and want in out
    print(f"{'ok:  ' if ok else 'FAIL:'} refused: {label} "
          f"{out.splitlines()[-1][:130] if out else 'no message'}")
    return ok


def field(p, key):
    return float(p[key])
