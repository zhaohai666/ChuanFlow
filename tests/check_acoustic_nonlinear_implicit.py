#!/usr/bin/env python3
"""5.524 (J6i): implicit-midpoint finite-amplitude (nonlinear) acoustics on the
two-fluid EOS acoustics layer (chflow-1d-twofluid).

usage: check_acoustic_nonlinear_implicit.py <exe> <case> <caseWood> <caseVent>

The explicit finite-amplitude arm of 5.454 is a symplectic Euler on the
barotropic isentropic system

    du/dt = -(1/rho_f) dp/dx - u du/dx,
    drho/dt = -d(rho u)/dx,     p = P(rho),

with the per-cell volume-additivity closure of TwoFluidAcousticBaro. Declaring
`acoustics{ nonlinear true; implicit true; }` advances the SAME staggered
system with the implicit midpoint rule

    X_new = X_old + dt R(0.5 (X_old + X_new)),  X = (u faces, rho cells),

pricing P(rho) and the face inertia at the midpoint. The unknowns are
interleaved per block [u_j, rho_j]; every momentum row couples to blocks
j-1, j, j+1 and every mass row to blocks i-1, i, i+1, so the exact Jacobian
(with the upwind branches frozen at the iterate) is block tridiagonal with
2x2 blocks, solved by a damped Newton with a residual Armijo line search.
There is NO acoustic CFL bound on this arm; a closed cavity still conserves
the acoustic mass integral to round-off (conservative upwind mass rows).

Witnesses:
  A. sealed deck at dt 4 ms (LIVE acoustic CFL 0.947 > 0.50, so the explicit
     twin is refused): an independent pure-Python damped block-Newton re-solves
     the midpoint system from the declared seed and matches every reported
     (rhoA, pT, aA, face u) frame to ~1e-12; closure triples, seeding, mass
     invariance, realizability, finite-amplitude crest speed/asymmetry, the
     linear limit at 0.1% amplitude, and the O(dt) gap to the explicit arm.
  B. coarse dt 20 ms (LIVE CFL ~4.7): still runs, the midpoint replay still
     closes, mass still invariant - the CFL bound is gone, not merely relaxed.
  C. aModel wood + liquidSoundSpeed (C1 > 0): the quadratic closure path and
     its declared Wood speed replay identically.
  D. openEnd outlet: the vent momentum / upwind mass rows carry real outflow;
     the replay closes and the mass leaves the line.
  E. `implicit false` == deleted key byte for byte; the removed
     nonlinear+implicit refusal is gone while the other acoustics refusals
     stay loud.
"""
import math
import re
import subprocess
import sys
import tempfile
from pathlib import Path

if len(sys.argv) != 5:
    raise SystemExit(__doc__)

EXE = sys.argv[1]
CASE = Path(sys.argv[2])
CASE_WOOD = Path(sys.argv[3])
CASE_VENT = Path(sys.argv[4])
TMP = Path(tempfile.mkdtemp(prefix="chflow-nlac-imp-"))

checks = 0
failures = []


def ok(name, cond, detail=""):
    global checks
    checks += 1
    print(f"{'ok:  ' if cond else 'FAIL:'} {name}" +
          (f"  [{detail}]" if detail and not cond else ""))
    if not cond:
        failures.append(name)


def run(path):
    r = subprocess.run([EXE, str(path)], capture_output=True, text=True)
    return r.returncode, r.stdout + r.stderr


def run_text(text, tag):
    p = TMP / (tag + ".dict")
    p.write_text(text)
    return run(p)


def parse_log(text):
    frames = []
    cur = None
    for line in text.splitlines():
        tok = line.replace("[chflow]", "").split()
        if not tok:
            continue
        if tok[0] == "t":
            if cur is not None:
                frames.append(cur)
            cur = {"t": float(tok[1]), "cell": {}, "node": {}}
        elif tok[0] == "cell" and cur is not None:
            i = int(tok[1])
            d = {}
            for k in range(2, len(tok) - 1):
                if tok[k] in ("alpha", "pA", "pT", "rhoA", "aA", "p"):
                    try:
                        d[tok[k]] = float(tok[k + 1])
                    except ValueError:
                        pass
            cur["cell"][i] = d
        elif tok[0] == "aunode" and cur is not None:
            cur["node"][int(tok[1])] = float(tok[3])
    if cur is not None:
        frames.append(cur)
    return frames


def block(text, name):
    return re.search(name + r"\s*\{(.*?)\}", text, re.S).group(1)


def scal(b, key, default=None):
    m = re.search(r"\b" + key + r"\s+([-+0-9.eE]+)", b)
    return float(m.group(1)) if m else default


def word(b, key, default=None):
    m = re.search(r"\b" + key + r"\s+(\w+)", b)
    return m.group(1) if m else default


class Model:
    """Independent implementation of the implicit-midpoint nonlinear acoustic
    step (same published closure and staggered template the kernel uses)."""

    def __init__(self, path):
        raw = Path(path).read_text()
        code = "\n".join(l.split("//")[0] for l in raw.splitlines())
        self.text = raw
        fl = block(code, "fluid")
        pi = block(code, "pipe")
        ini = block(code, "initial")
        ac = block(code, "acoustics")
        tm = block(code, "time")
        self.rhoL = scal(fl, "rhoL")
        self.rhoG = scal(fl, "rhoG")
        self.gasR = scal(fl, "gasR")
        self.T0 = scal(ini, "temperature")
        self.alpha0 = scal(ini, "alpha")
        self.length = scal(pi, "length")
        self.n = int(scal(pi, "sections"))
        self.dx = self.length / self.n
        self.dt = scal(tm, "dt")
        self.gauge = scal(ac, "initialGauge")
        self.sigma = scal(ac, "pulseWidth", 0.0) * self.length
        self.centre = scal(ac, "pulseCentre", 0.25) * self.length
        self.pulse = word(ac, "pulseMode", "standing")
        self.openEnd = word(ac, "openEnd", "outlet")
        aModel = word(ac, "aModel", "twoPhase")
        aL = scal(ac, "liquidSoundSpeed", 0.0)
        self.pbar = self.rhoG * self.gasR * self.T0
        self.rhobar = self.alpha0 * self.rhoL + (1.0 - self.alpha0) * self.rhoG
        x_liq = self.alpha0 * self.rhoL / self.rhobar
        self.C2 = (1.0 - x_liq) * self.gasR * self.T0
        self.C1 = (x_liq / (self.rhoL * self.rhoL * aL * aL)
                   if aL > 0.0 else 0.0)
        if aModel == "eos":
            self.C1 = 0.0
            self.C2 = self.gasR * self.T0
        self.E = 1.0 / self.rhobar + self.C1 * self.pbar \
            - self.C2 / self.pbar
        self.a0 = math.sqrt(1.0 / (self.rhobar * self.rhobar
                                   * (self.C1 + self.C2 / (self.pbar
                                                           * self.pbar))))
        sealed = self.openEnd == "none"
        self.vent_in = self.openEnd == "inlet" and not sealed
        self.vent_out = not self.vent_in and not sealed

    # ---- barotropic closure and its derivative ---------------------------
    def price(self, r):
        D = self.E - 1.0 / r
        if self.C1 > 0.0:
            disc = math.sqrt(D * D + 4.0 * self.C1 * self.C2)
            p = (0.5 * (D + disc) / self.C1 if D >= 0.0
                 else 2.0 * self.C2 / (disc - D))
        else:
            if not D < 0.0:
                raise ValueError("gas-free limit")
            p = -self.C2 / D
        if not p > 0.0:
            raise ValueError("vacuum")
        c2 = p * p / (r * r * (self.C1 * p * p + self.C2))
        return p, c2

    def seed(self):
        n, dx = self.n, self.dx
        rhoA, pT, aA, ucell = [], [], [], []
        for i in range(n):
            xc = i * dx + 0.5 * dx
            q = ((xc - self.centre) / self.sigma
                 if self.sigma > 0.0 else 0.0)
            p0 = self.pbar + (self.gauge * math.exp(-q * q)
                              if self.sigma > 0.0 else self.gauge)
            r = 1.0 / (self.E - self.C1 * p0 + self.C2 / p0)
            rhoA.append(r)
            pT.append(p0)
            aA.append(math.sqrt(p0 * p0
                                / (r * r * (self.C1 * p0 * p0 + self.C2))))
            ucell.append(math.sqrt(self.C2) * math.log(p0 / self.pbar))
        uA = [0.0] * (n + 1)
        if self.pulse == "traveling":
            for j in range(1, n):
                uA[j] = 0.5 * (ucell[j - 1] + ucell[j])
            uA[0] = ucell[0] if self.vent_in else 0.0
            uA[n] = ucell[n - 1] if self.vent_out else 0.0
        return uA, rhoA, pT, aA

    # ---- block-tridiagonal helpers (2x2 blocks, partial pivoting) --------
    @staticmethod
    def _solve2(M, r):
        a = [M[0], M[1], M[2], M[3]]
        rr = list(r)
        if abs(a[2]) > abs(a[0]):
            a[0], a[2] = a[2], a[0]
            a[1], a[3] = a[3], a[1]
            rr[0], rr[1] = rr[1], rr[0]
        if abs(a[0]) < 1e-300:
            return None
        f = a[2] / a[0]
        b3 = a[3] - f * a[1]
        if abs(b3) < 1e-300:
            return None
        z1 = (rr[1] - f * rr[0]) / b3
        z0 = (rr[0] - a[1] * z1) / a[0]
        return [z0, z1]

    @staticmethod
    def _leftsolve2(M, N):
        U = [0.0] * 4
        for c in range(2):
            z = Model._solve2(M, [N[c], N[2 + c]])
            if z is None:
                return None
            U[c], U[2 + c] = z
        return U

    @staticmethod
    def _solve_block(diag, lower, upper, rhs, nb):
        Ub = [None] * nb
        bp = [None] * nb
        z = Model._solve2(diag[0], rhs[0])
        if z is None:
            return None
        bp[0] = z
        if nb > 1:
            Ub[0] = Model._leftsolve2(diag[0], upper[0])
            if Ub[0] is None:
                return None
        for i in range(1, nb):
            Lm, Um = lower[i - 1], Ub[i - 1]
            M = [diag[i][r * 2 + k]
                 - sum(Lm[r * 2 + j] * Um[j * 2 + k] for j in range(2))
                 for r in range(2) for k in range(2)]
            Lv = [Lm[0] * bp[i - 1][0] + Lm[1] * bp[i - 1][1],
                  Lm[2] * bp[i - 1][0] + Lm[3] * bp[i - 1][1]]
            z = Model._solve2(M, [rhs[i][0] - Lv[0], rhs[i][1] - Lv[1]])
            if z is None:
                return None
            bp[i] = z
            if i < nb - 1:
                Ub[i] = Model._leftsolve2(M, upper[i])
                if Ub[i] is None:
                    return None
        x = [None] * nb
        x[nb - 1] = bp[nb - 1]
        for i in range(nb - 2, -1, -1):
            Um = Ub[i]
            xu = x[i + 1]
            Uv = [Um[0] * xu[0] + Um[1] * xu[1],
                  Um[2] * xu[0] + Um[3] * xu[1]]
            x[i] = [bp[i][0] - Uv[0], bp[i][1] - Uv[1]]
        return x

    # ---- residual + analytic Jacobian -------------------------------------
    def assemble(self, uOld, rOld, X, wantJ):
        n, dx, dt = self.n, self.dx, self.dt
        nb = n + 1
        uNew = [X[j][0] for j in range(nb)]
        rNew = [X[i][1] for i in range(n)]
        um = [0.5 * (uOld[j] + uNew[j]) for j in range(nb)]
        rm = [0.5 * (rOld[i] + rNew[i]) for i in range(n)]
        try:
            pm, c2m = [], []
            for i in range(n):
                p, c2 = self.price(rm[i])
                pm.append(p)
                c2m.append(c2)
        except (ValueError, ZeroDivisionError):
            return None, None, None, None
        H = [[0.0, 0.0] for _ in range(nb)]
        D = [[0.0] * 4 for _ in range(nb)]
        Lb = [[0.0] * 4 for _ in range(nb - 1)]
        Ub = [[0.0] * 4 for _ in range(nb - 1)]

        def add(rb, rc, cb, cc, v):
            if not wantJ or v == 0.0:
                return
            if cb == rb:
                D[rb][rc * 2 + cc] += v
            elif cb == rb - 1:
                Lb[rb - 1][rc * 2 + cc] += v
            elif cb == rb + 1:
                Ub[rb][rc * 2 + cc] += v
            else:
                raise RuntimeError("stencil out of range")

        for j in range(nb):
            if (j == 0 and not self.vent_in) or (j == n and not self.vent_out):
                H[j][0] = uNew[j]
                add(j, 0, j, 0, 1.0)
                continue
            if j == 0:
                rg = 0.5 * (self.rhobar + rm[0])
                B = 1.0 / (rg * 0.5 * dx)
                press = -(self.pbar - pm[0]) * B
                u0, u1 = um[0], um[1]
                pos = u0 > 0.0
                adv = (u0 * u0 / dx if pos else u0 * (u0 - u1) / dx)
                H[j][0] = uNew[j] - uOld[j] - dt * (press - adv)
                add(j, 0, j, 0, 1.0)
                dfdu0 = -(2.0 * u0 / dx if pos else (2.0 * u0 - u1) / dx)
                dfdu1 = 0.0 if pos else u0 / dx
                dfdr = B * c2m[0] + (self.pbar - pm[0]) * 0.5 * B / rg
                add(j, 0, j, 0, -dt * 0.5 * dfdu0)
                add(j, 0, j + 1, 0, -dt * 0.5 * dfdu1)
                add(j, 0, j, 1, -dt * 0.5 * dfdr)
                continue
            if j == n:
                rg = 0.5 * (self.rhobar + rm[n - 1])
                B = 1.0 / (rg * 0.5 * dx)
                press = -(self.pbar - pm[n - 1]) * B
                un, up = um[n], um[n - 1]
                pos = un > 0.0
                adv = (un * (un - up) / dx if pos else un * un / dx)
                H[j][0] = uNew[j] - uOld[j] - dt * (press - adv)
                add(j, 0, j, 0, 1.0)
                dfdun = -((2.0 * un - up) / dx if pos else 2.0 * un / dx)
                dfdup = un / dx if pos else 0.0
                dfdr = B * c2m[n - 1] \
                    + (self.pbar - pm[n - 1]) * 0.5 * B / rg
                add(j, 0, j, 0, -dt * 0.5 * dfdun)
                add(j, 0, j - 1, 0, -dt * 0.5 * dfdup)
                add(j, 0, j - 1, 1, -dt * 0.5 * dfdr)
                continue
            dxsum = 2.0 * dx
            rf = 0.5 * (rm[j - 1] + rm[j])
            df = 0.5 * dxsum
            diff = pm[j] - pm[j - 1]
            press = -diff / (rf * df)
            adv = um[j] * (um[j + 1] - um[j - 1]) / dxsum
            H[j][0] = uNew[j] - uOld[j] - dt * (press - adv)
            add(j, 0, j, 0, 1.0)
            dfdumS = -(um[j + 1] - um[j - 1]) / dxsum
            dfdumR = -um[j] / dxsum
            dfdumL = um[j] / dxsum
            add(j, 0, j, 0, -dt * 0.5 * dfdumS)
            add(j, 0, j + 1, 0, -dt * 0.5 * dfdumR)
            add(j, 0, j - 1, 0, -dt * 0.5 * dfdumL)
            dfdrmL = c2m[j - 1] / (rf * df) + diff / (rf * rf * df) * 0.5
            dfdrmR = -c2m[j] / (rf * df) + diff / (rf * rf * df) * 0.5
            add(j, 0, j - 1, 1, -dt * 0.5 * dfdrmL)
            add(j, 0, j, 1, -dt * 0.5 * dfdrmR)

        def mflux(j):
            if j == 0:
                if not self.vent_in:
                    return 0.0, 0.0, 0.0, -2
                u = um[0]
                if u > 0.0:
                    return u * self.rhobar, self.rhobar, 0.0, -1
                return u * rm[0], rm[0], u, 0
            if j == n:
                if not self.vent_out:
                    return 0.0, 0.0, 0.0, -2
                u = um[n]
                if u > 0.0:
                    return u * rm[n - 1], rm[n - 1], u, n - 1
                return u * self.rhobar, self.rhobar, 0.0, -1
            u = um[j]
            if u > 0.0:
                return u * rm[j - 1], rm[j - 1], u, j - 1
            return u * rm[j], rm[j], u, j

        for i in range(n):
            mfL, dudL, drL, rcL = mflux(i)
            mfR, dudR, drR, rcR = mflux(i + 1)
            coeff = dt / dx
            H[i][1] = rNew[i] - rOld[i] + coeff * (mfR - mfL)
            add(i, 1, i, 1, 1.0)
            add(i, 1, i + 1, 0, coeff * 0.5 * dudR)
            if rcR >= 0:
                add(i, 1, rcR, 1, coeff * 0.5 * drR)
            add(i, 1, i, 0, -coeff * 0.5 * dudL)
            if rcL >= 0:
                add(i, 1, rcL, 1, -coeff * 0.5 * drL)
        H[n][1] = X[n][1]
        add(n, 1, n, 1, 1.0)
        return H, D, Lb, Ub

    def step(self, uOld, rOld):
        n = self.n
        nb = n + 1
        X = [[uOld[j], 0.0] for j in range(nb)]
        for i in range(n):
            X[i][1] = rOld[i]
        su = max(1.0, max(abs(v) for v in uOld))
        sr = max(1.0, max(abs(v) for v in rOld))

        def norm(H):
            v = 0.0
            for i in range(n):
                v = max(v, abs(H[i][0]) / su, abs(H[i][1]) / sr)
            v = max(v, abs(H[n][0]) / su, abs(H[n][1]) / sr)
            return v

        tol = 1e-12
        done = False
        for _ in range(30):
            H, D, Lb, Ub = self.assemble(uOld, rOld, X, True)
            if H is None:
                raise RuntimeError("unpriceable midpoint")
            phi = norm(H)
            if phi <= tol:
                done = True
                break
            rhs = [[-H[i][0], -H[i][1]] for i in range(nb)]
            dX = self._solve_block(D, Lb, Ub, rhs, nb)
            if dX is None:
                raise RuntimeError("singular block")
            lam = 1.0
            accepted = False
            for _ls in range(12):
                Xt = [[X[i][0] + lam * dX[i][0],
                       X[i][1] + lam * dX[i][1]] for i in range(nb)]
                Ht, _, _, _ = self.assemble(uOld, rOld, Xt, False)
                if Ht is not None and (norm(Ht) <= (1.0 - 1e-4 * lam) * phi
                                       or norm(Ht) <= tol):
                    X = Xt
                    accepted = True
                    break
                lam *= 0.5
            if not accepted:
                raise RuntimeError("line search stalled")
        if not done:
            H, _, _, _ = self.assemble(uOld, rOld, X, False)
            if H is not None and norm(H) <= tol:
                done = True
        if not done:
            raise RuntimeError("Newton not converged")
        uNew = [X[j][0] for j in range(nb)]
        if not self.vent_in:
            uNew[0] = 0.0
        if not self.vent_out:
            uNew[n] = 0.0
        rNew = [X[i][1] for i in range(n)]
        pT, aA = [], []
        for i in range(n):
            p, _ = self.price(rNew[i])
            pT.append(p)
            aA.append(math.sqrt(p * p
                                / (rNew[i] * rNew[i]
                                   * (self.C1 * p * p + self.C2))))
        return uNew, rNew, pT, aA

    def replay(self, text):
        fr = parse_log(text)
        uA, rhoA, pT, aA = self.seed()
        worst = [0.0, 0.0, 0.0, 0.0]
        for k, f in enumerate(fr):
            if k > 0:
                uA, rhoA, pT, aA = self.step(uA, rhoA)
            er = ep = ea = eu = 0.0
            for i in range(self.n):
                d = f["cell"][i]
                er = max(er, abs(d["rhoA"] - rhoA[i]) / rhoA[i])
                ep = max(ep, abs(d["pT"] - pT[i]) / pT[i])
                ea = max(ea, abs(d["aA"] - aA[i]) / aA[i])
            for j in range(self.n + 1):
                eu = max(eu, abs(f["node"].get(j, 0.0) - uA[j]))
            worst = [max(w, x) for w, x in zip(worst, (er, ep, ea, eu))]
        return fr, worst


def closure_check(name, text, M):
    fr = parse_log(text)
    worst_p = worst_c = 0.0
    positive = True
    for f in fr:
        for i, d in f["cell"].items():
            p, c2 = M.price(d["rhoA"])
            worst_p = max(worst_p, abs(p - d["pT"]) / d["pT"])
            worst_c = max(worst_c, abs(math.sqrt(c2) - d["aA"]) / d["aA"])
            if not (d["pT"] > 0.0 and d["rhoA"] > 0.0
                    and math.isfinite(d["pT"])):
                positive = False
    ok(name + f": reported (rhoA, pT, aA) triples sit on the independent "
       f"barotropic closure (p {worst_p:.2e}, c {worst_c:.2e})",
       worst_p <= 1e-9 and worst_c <= 1e-9 and positive,
       f"p {worst_p:.2e} c {worst_c:.2e} positive {positive}")


def mass_spread(text, M):
    fr = parse_log(text)
    mass = [sum(d["rhoA"] * M.dx for d in f["cell"].values()) for f in fr]
    return (max(mass) - min(mass)) / mass[0], fr, mass


def crest_stats(fr, M, amp):
    """Peak travel and half-height leading/trailing gaps (relative to the
    peak cell centre) in arc metres, re-derived from the reported pA cells."""
    def level_pos(f, level):
        s = 1.0 if amp > 0 else -1.0
        Y = [s * f["cell"][i]["pA"] for i in range(M.n)]
        k = max(range(len(Y)), key=lambda j: Y[j])
        tgt = level * Y[k]

        def cross(step):
            j = k
            while 0 <= j + step < len(Y):
                if (Y[j] - tgt) * (Y[j + step] - tgt) <= 0 \
                        and Y[j] != Y[j + step]:
                    w = (Y[j] - tgt) / (Y[j] - Y[j + step])
                    if step > 0:
                        return (j + 0.5 + w) * M.dx
                    return (j + 0.5 - w) * M.dx
                j += step
            return None
        return cross(1), cross(-1), (k + 0.5) * M.dx

    xl0, xr0, x0 = level_pos(fr[0], 0.5)
    xl1, xr1, x1 = level_pos(fr[-1], 0.5)
    yl0, yr0, y0 = level_pos(fr[0], 1.0)
    yl1, yr1, y1 = level_pos(fr[-1], 1.0)
    return {
        "travel": y1 - y0,
        "lead": (xl1 - x1) / (xl0 - x0),
        "trail": (x1 - xr1) / (x0 - xr0),
    }

def main():
    TMP.mkdir(parents=True, exist_ok=True)
    M = Model(CASE)
    base = CASE.read_text()

    # ---- A. sealed deck, independent midpoint replay ---------------------
    print("Part A: sealed implicit-midpoint nonlinear acoustics")
    rc, out = run(CASE)
    ok("A: implicit nonlinear arm exits 0", rc == 0,
       out.splitlines()[-1] if out else "no output")
    fr, worst = M.replay(out)
    ok("A: >20 frames reported", len(fr) > 20, f"{len(fr)}")
    ok("A: pT / rhoA / aA ride the cell rows",
       all("pT" in f["cell"][i] and "rhoA" in f["cell"][i]
           and "aA" in f["cell"][i] for f in fr for i in f["cell"]))
    closure_check("A", out, M)
    ok("A: independent damped block-Newton midpoint replay matches every "
       "frame (rhoA %.2e pT %.2e aA %.2e u %.2e)"
       % tuple(worst),
       max(worst) <= 1e-8, f"worst {worst}")
    spread, _, _ = mass_spread(out, M)
    ok("A: closed cavity conserves the acoustic mass integral (rel spread "
       f"{spread:.2e})", spread <= 1e-10)
    # the LIVE CFL of this deck is > 0.5: the explicit nonlinear twin refuses
    no_impl = base.replace("    implicit true;\n", "")
    rcE, outE = run_text(no_impl, "A_explicit")
    ok("A: the explicit nonlinear twin is refused by the live-speed CFL "
       "guard at this dt",
       rcE != 0 and "nonlinear acoustic CFL violated" in outE,
       outE.splitlines()[-1] if outE else "no output")
    # finite amplitude: crest outruns the small-signal speed and steepens
    st = crest_stats(fr, M, M.gauge)
    lin_travel = M.a0 * (fr[-1]["t"] - fr[0]["t"])
    ok("A: the implicit midpoint keeps the finite-amplitude crest speed "
       f"(crest {st['travel']:.2f} m vs linear {lin_travel:.2f} m)",
       st["travel"] > lin_travel + 1.0)
    ok("A: the compression steepens on its leading face and spreads on its "
       f"trailing one (x{st['lead']:.3f} / x{st['trail']:.3f})",
       st["lead"] <= 0.9 and st["trail"] >= 1.05)
    # coarse dt: LIVE CFL ~4.7, still runs and replay closes, mass invariant
    coarse = base.replace("dt 0.004;", "dt 0.02;")
    rcC, outC = run_text(coarse, "A_coarse")
    ok("A: coarse dt 20 ms (live acoustic CFL ~4.7) exits 0", rcC == 0,
       outC.splitlines()[-1] if outC else "no output")
    if rcC == 0:
        frC, worstC = Model(TMP / "A_coarse.dict").replay(outC)
        ok("A: coarse-dt midpoint replay matches every frame (max %.2e)"
           % max(worstC), max(worstC) <= 1e-8, f"worst {worstC}")
        spreadC, _, _ = mass_spread(outC, M)
        ok("A: coarse-dt closed cavity still conserves mass (rel %.2e)"
           % spreadC, spreadC <= 1e-10)

    # ---- B. fine dt gap to the explicit arm + linear limit ----------------
    print("Part B: O(dt) gap to the explicit arm and linear limit")
    rms = {}
    for dt in ("0.002", "0.001"):
        d_imp = base.replace("dt 0.004;", f"dt {dt};")
        d_exp = d_imp.replace("    implicit true;\n", "")
        rci, outi = run_text(d_imp, f"B_imp_{dt}")
        rce, oute = run_text(d_exp, f"B_exp_{dt}")
        ok(f"B: implicit and explicit arms exit 0 at dt={dt}",
           rci == 0 and rce == 0, f"rc={rci},{rce}")
        fi, fe = parse_log(outi)[-1]["cell"], parse_log(oute)[-1]["cell"]
        rms[dt] = math.sqrt(sum((fi[i]["pA"] - fe[i]["pA"]) ** 2
                                for i in fi) / len(fi))
    ok("B: implicit midpoint and explicit symplectic Euler discretise the "
       "same system (rms gap shrinks under dt/2: %.1f -> %.1f Pa)"
       % (rms["0.002"], rms["0.001"]),
       rms["0.002"] < 1000.0 and rms["0.001"] < 0.7 * rms["0.002"])
    tiny = base.replace("initialGauge 5e4;", "initialGauge 1e3;")
    rcT, outT = run_text(tiny, "B_tiny")
    ok("B: tiny-amplitude implicit deck exits 0", rcT == 0, f"rc={rcT}")
    if rcT == 0:
        frT = parse_log(outT)
        stT = crest_stats(frT, M, 1e3)
        linT = M.a0 * (frT[-1]["t"] - frT[0]["t"])
        ok("B: at 0.1% amplitude the implicit midpoint recovers the linear "
           f"travel ({stT['travel']:.2f} vs {linT:.2f} m)",
           abs(stT["travel"] / linT - 1.0) <= 0.02)
        ok("B: and the profile stays symmetric (lead x%.3f, trail x%.3f)"
           % (stT["lead"], stT["trail"]),
           abs(stT["lead"] - 1.0) <= 0.05
           and abs(stT["trail"] - 1.0) <= 0.05)

    # ---- C. wood closure with C1 > 0 -------------------------------------
    print("Part C: quadratic closure with declared liquid compliance")
    MW = Model(CASE_WOOD)
    rcW, outW = run(CASE_WOOD)
    ok("C: wood implicit arm exits 0", rcW == 0,
       outW.splitlines()[-1] if outW else "no output")
    frW, worstW = MW.replay(outW)
    closure_check("C", outW, MW)
    ok("C: independent midpoint replay matches every wood frame (max %.2e)"
       % max(worstW), max(worstW) <= 1e-8, f"worst {worstW}")
    spreadW, _, _ = mass_spread(outW, MW)
    ok("C: wood closed cavity conserves mass (rel %.2e)" % spreadW,
       spreadW <= 1e-10)
    # undisturbed cell reports the declared Wood mixture speed with C1
    a_seen = [d["aA"] for d in frW[0]["cell"].values()
              if abs(d["pA"]) < 1e-3 * abs(MW.gauge)]
    a_gas_only = math.sqrt(1.0 / (MW.rhobar ** 2
                                  * (MW.C2 / (MW.pbar * MW.pbar))))
    ok("C: the declared liquid compliance lowers the Wood speed below the "
       f"gas-only value (a0 {MW.a0:.6f} vs {a_gas_only:.6f} m/s)",
       a_gas_only / MW.a0 - 1.0 > 1e-2)
    ok("C: near-undisturbed cells report the Wood mixture speed with the "
       f"declared liquid compliance (a0 {MW.a0:.6f})",
       a_seen and max(abs(a / MW.a0 - 1.0) for a in a_seen) <= 1e-4,
       f"seen {a_seen[:1]}")

    # ---- D. vented line ---------------------------------------------------
    print("Part D: vented line (openEnd outlet)")
    MV = Model(CASE_VENT)
    rcV, outV = run(CASE_VENT)
    ok("D: vented implicit arm exits 0", rcV == 0,
       outV.splitlines()[-1] if outV else "no output")
    frV, worstV = MV.replay(outV)
    closure_check("D", outV, MV)
    ok("D: independent midpoint replay matches every vent frame (max %.2e)"
       % max(worstV), max(worstV) <= 1e-8, f"worst {worstV}")
    _, frV2, massV = mass_spread(outV, MV)
    rel_mass = abs(massV[-1] - massV[0]) / massV[0]
    ok("D: the vent carries real outflow (acoustic mass leaves the line, "
       f"rel {rel_mass:.2e})", rel_mass > 1e-5)
    umax = max(abs(f["node"][MV.n]) for f in frV2)
    ok("D: the vent face velocity is active (max |u_n| %.2e)" % umax,
       umax > 1e-4)
    ok("D: the hard-wall end stays pinned (u_0 == 0 on every frame)",
       all(abs(f["node"][0]) == 0.0 for f in frV2))

    # ---- E. default byte identity and loud refusals ----------------------
    print("Part E: byte-identical default and loud refusals")
    stable = base.replace("dt 0.004;", "dt 0.002;")
    impl_false = stable.replace("    implicit true;\n", "    implicit false;\n")
    rcf, outf = run_text(impl_false, "E_false")
    rcb, outb = run_text(stable.replace("    implicit true;\n", ""), "E_bare")
    ok("E: nonlinear implicit false exits 0", rcf == 0, f"rc={rcf}")
    ok("E: nonlinear implicit false is byte-identical to the deleted key",
       rcf == 0 and rcb == 0 and outf == outb)

    def refuses(tag, text, needle):
        rc, out = run_text(text, "E_" + tag)
        ok(f"E: {tag} refused loudly with {needle!r}",
           rc != 0 and needle in out,
           out.splitlines()[-1] if out else "no output")

    refuses("soundSpeed",
            base.replace("    nonlinear true;\n",
                         "    nonlinear true;\n    soundSpeed 300;\n"),
            "needs a model-derived wave speed")
    refuses("nonBooleanImplicit",
            base.replace("    implicit true;\n", "    implicit yes;\n"),
            "acoustics implicit must be true or false")
    refuses("vacuumSeed",
            base.replace("initialGauge 5e4;", "initialGauge -1.2e6;"),
            "cannot price the starting state")

    print()
    print("checks:", checks, "failures:", len(failures))
    if failures:
        for f in failures:
            print("FAILED:", f)
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
