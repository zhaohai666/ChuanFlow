#!/usr/bin/env python3
"""5.555 (COMPMULTI): opt-in composition mixture (`mixture{}`) and one-step
Arrhenius reaction on the density-based compressible app.

`mixture{}` declares per-species EOS (idealGas or pengRobinson) carried as
mass fractions Y_k beside mass/momentum/energy and an optional single-step
reaction fuel + s oxidiser -> (1+s) product with
    omega = A rho^2 Y_fuel Y_oxidiser exp(-Ea/(Ru T))   [kg/(m^3 s)]
and heat release q [J/kg fuel]. The HEM closure lives app-side in
CompositionEos.h; cf3d only sees (rho, e, Y) -> (T, p, c).

This checker restates everything independently (stdlib only) and holds the
nine decks in tests/cases/compressibleMultiphase/:

  1. case.dict -- two ideal gases (air 3 bar / helium 1 bar) across a
     diaphragm. The checker solves the exact two-gas Riemann problem itself
     (star pressure/velocity, left/right acoustic speeds, contact and shock
     positions), compares the star plateau / contact / shock of the VTU with
     it, re-derives p and c per cell from the all-ideal closed-form mixture
     closure, checks Y bounded and summing to 1, exact species/mass/energy
     conservation on every frame and the `mixture` frame log rows.
  2. casePrSpecies.dict vs casePrSpeciesMixture.dict -- one Peng-Robinson
     species through the standing `eos{ type pengRobinson; }` arm and
     through `mixture{}`; every cell field must agree (rho/p/T/c 1e-7
     relative, U 1e-5 absolute) and the PR species echo must carry the
     declared critical point / molar mass / cp coefficients.
  3. caseMixedHem.dict -- air (idealGas) + CO2 (pengRobinson) HEM mixture.
     The checker owns an independent PR cubic root (stable gas branch only),
     departure energy, (v, e) -> (T, p) damped Newton solve and
     central-difference isentropic sound speed; per cell it re-derives
     v(T, p, Y) = 1/rho (1e-9), re-solves (T, p) from the written energy
     (1e-8), re-derives c (1e-6), and checks the seeded start energy,
     species/mass/energy conservation and the mixture log rows.
  4. caseIgnition.dict -- homogeneous constant-volume ignition on the `rk2`
     arm. The checker integrates the same ODE independently with its own
     RK4 inside the length of the run and grades every frame's Tmean (1e-5
     relative) and mass fractions (1e-5 absolute); holds E + q m_fuel and the
     stoichiometric invariants (m_ox - s m_fuel, m_prod - (1+s)(m_fuel0 -
     m_fuel)) constant; and halving dt must cut the error against RK4 by
     ~4 (rk2 is second order in time).
  5. caseReactionShock.dict -- one-step reaction shock. The checker solves
     the CJ detonation (Rankine-Hugoniot jump with the sonic condition
     w2 = c2) for this mixture's own heat release and measures the front
     position from the Y_products = 0.5 crossing at t = 2e-4 and t = 3e-4:
     the observed front speed must sit within 2% of the independent D_CJ
     (the driver-supported wave runs about 1.6% above the free CJ value at
     this resolution). Checks the untouched ahead state, the fully burnt
     plateau, mass/momentum-with-impulse/E+q m_fuel and stoichiometric
     invariants frame by frame, and the closure/energy of the final VTU.
  6. caseSlabRegion.dict -- `slab` initial region in a uniform resting gas.
     HLLC mass flux is zero on every face, so Y_helium must be exactly the
     geometric indicator x0 <= x < x1, species masses exact multiples of
     rho V, the state frozen across frames, and the region echo exact.
  7. caseBubble.dict -- `circle` initial region (2D shock-bubble). The
     checker counts the cells whose centres lie inside the declared circle
     from the geometry, prices the exact initial species masses, holds
     frame-by-frame conservation, re-derives (T, c) per cell (1e-8), checks
     Y in [0, 1] summing to 1, and checks the helium mass centroid moved
     right, the rms radius grew and the Y_helium field is a non-trivially
     mixed 2D deformation.
  8. caseLegacySod.dict -- the standing 80-cell Sod deck with no mixture
     block: no `mixture`/`reaction` log text, no T/c/Y_* VTU fields, exact
     conservation, and the VTU checked against the checker's own exact
     single-gas Sod Riemann solution.
  9. Loud refusals: every cross-gate and declaration error (mixture vs
     eos/fluid/viscous/heatFlux/transport/implicit/steady/muscl/
     characteristic, mixture{} / reaction{} / species keys and bounds, Y{}
     completeness and sum, region declarations and overlap).

usage: check_compressible_multiphase.py <compressible-binary> <case.dict>
       (the case.dict of tests/cases/compressibleMultiphase/)
"""
import math
import os
import re
import subprocess
import sys
import tempfile

if len(sys.argv) != 3:
    raise SystemExit("usage: check_compressible_multiphase.py <exe> <case.dict>")

EXE = os.path.abspath(sys.argv[1])
CASE = os.path.abspath(sys.argv[2])
CASES = os.path.dirname(CASE)

RGAS = 8.314462618
PR_A = 0.45724
PR_B = 0.07780


# ===========================================================================
# independent thermodynamics (stdlib only, restated from the published forms)
# ===========================================================================
def pr_kappa(omega):
    if omega <= 0.491:
        return 0.37464 + 1.54226 * omega - 0.26992 * omega * omega
    return (0.379642 + 1.48503 * omega - 0.164423 * omega * omega
            + 0.016666 * omega ** 3)


class Species:
    def __init__(self, name, kind, gamma=None, molarMass=None,
                 Tc=None, Pc=None, omega=None, M=None, cpA=None, cpB=None):
        self.name = name
        self.real = kind == "pengRobinson"
        if not self.real:
            assert kind == "idealGas"
            self.gamma = gamma
            self.M = molarMass
            self.R = RGAS / molarMass
        else:
            self.Tc, self.Pc, self.omega = Tc, Pc, omega
            self.M, self.cpA, self.cpB = M, cpA, cpB
            self.R = RGAS / M
            self.aC = PR_A * RGAS * RGAS * Tc * Tc / Pc
            self.b = PR_B * RGAS * Tc / Pc
            self.kappa = pr_kappa(omega)

    def alpha(self, T):
        if not self.real:
            return 0.0, 0.0
        s = math.sqrt(T / self.Tc)
        f = 1.0 + self.kappa * (1.0 - s)
        root = math.sqrt(T * self.Tc)
        a = self.aC * f * f
        da = -self.aC * self.kappa * f / root
        return a, da

    def _p_molar(self, v, T):
        a, _ = self.alpha(T)
        return RGAS * T / (v - self.b) - a / (v * v + 2.0 * self.b * v - self.b * self.b)

    def v_molar(self, T, p):
        """Stable gas root of the PR cubic by bisection (dp/dv < 0 enforced)."""
        if not (T > 0.0 and p > 0.0):
            raise ValueError("non-positive T or p")
        vLo = self.b * (1.0 + 1e-12)
        if not (self._p_molar(vLo, T) > p):
            raise ValueError("no gas root (p at covolume <= p)")
        vHi = RGAS * T / p + 4.0 * self.b
        for _ in range(200):
            if self._p_molar(vHi, T) <= p:
                break
            vHi *= 2.0
        else:
            raise ValueError("no gas root bracket")
        lo, hi = vLo, vHi
        for _ in range(200):
            mid = 0.5 * (lo + hi)
            if self._p_molar(mid, T) > p:
                lo = mid
            else:
                hi = mid
            if hi - lo <= 1e-14 * hi:
                break
        v = 0.5 * (lo + hi)
        a, _ = self.alpha(T)
        den = v * v + 2.0 * self.b * v - self.b * self.b
        dpdv = -RGAS * T / ((v - self.b) ** 2) + a * (2.0 * v + 2.0 * self.b) / (den * den)
        if not (dpdv < 0.0):
            raise ValueError("PR root is not the stable gas branch")
        return v

    def v_spec(self, T, p):
        if not self.real:
            return self.R * T / p
        return self.v_molar(T, p) / self.M

    def e_mass(self, T, p):
        if not self.real:
            return self.R * T / (self.gamma - 1.0)
        v = self.v_molar(T, p)
        a, da = self.alpha(T)
        sq2 = math.sqrt(2.0)
        L = math.log((v + (1.0 + sq2) * self.b) / (v + (1.0 - sq2) * self.b))
        uDep = (T * da - a) * L / (2.0 * sq2 * self.b)
        return (self.cpA * T + 0.5 * self.cpB * T * T - RGAS * T + uDep) / self.M

    def cv_guess(self):
        if not self.real:
            return self.R / (self.gamma - 1.0)
        return self.cpA / self.M - self.R


class Mixture:
    def __init__(self, species):
        self.sp = species

    def all_ideal(self):
        return all(not s.real for s in self.sp)

    def ideal_parts(self, Y):
        RG = sum(y * s.R for y, s in zip(Y, self.sp))
        cvG = sum(y * s.R / (s.gamma - 1.0) for y, s in zip(Y, self.sp))
        return RG, cvG

    def v_e(self, Y, T, p):
        v = 0.0
        e = 0.0
        for y, s in zip(Y, self.sp):
            if y == 0.0:
                continue
            v += y * s.v_spec(T, p)
            e += y * s.e_mass(T, p)
        return v, e

    def state_closed_form(self, rho, e, Y):
        """All-ideal closed form: returns (T, p, c)."""
        RG, cvG = self.ideal_parts(Y)
        T = e / cvG
        p = rho * RG * T
        c = math.sqrt((1.0 + RG / cvG) * p / rho)
        return T, p, c

    def solve_tp(self, vTarget, eTarget, Y, T0=300.0, p0=1.0e5):
        """Independent damped 2x2 Newton on v(T,p)=vT, e(T,p)=eT."""
        T, p = T0, p0
        tolV = 1e-12 * abs(vTarget)
        tolE = 1e-12 * max(abs(eTarget), 1.0)
        for _ in range(80):
            fv = self.v_e(Y, T, p)[0] - vTarget
            fe = self.v_e(Y, T, p)[1] - eTarget
            if abs(fv) <= tolV and abs(fe) <= tolE:
                return T, p
            dT = 1e-7 * T
            dp = 1e-7 * p
            vTp, eTp = self.v_e(Y, T + dT, p)
            vTm, eTm = self.v_e(Y, T - dT, p)
            vPp, ePp = self.v_e(Y, T, p + dp)
            vPm, ePm = self.v_e(Y, T, p - dp)
            j11 = (vTp - vTm) / (2.0 * dT)
            j12 = (vPp - vPm) / (2.0 * dp)
            j21 = (eTp - eTm) / (2.0 * dT)
            j22 = (ePp - ePm) / (2.0 * dp)
            det = j11 * j22 - j12 * j21
            if det == 0.0 or not math.isfinite(det):
                raise ValueError("singular HEM Jacobian")
            dTs = (-fv * j22 + fe * j12) / det
            dps = (-j11 * fe + j21 * fv) / det
            alpha = 1.0
            while alpha > 1e-10 and not (T + alpha * dTs > 0.0 and p + alpha * dps > 0.0):
                alpha *= 0.5
            if not (alpha > 1e-10):
                raise ValueError("HEM Newton left the hot half-line")
            T += alpha * dTs
            p += alpha * dps
        raise ValueError("HEM Newton did not converge")

    def state(self, rho, e, Y):
        """Full HEM state: returns (T, p, c) via independent solve."""
        if self.all_ideal():
            return self.state_closed_form(rho, e, Y)
        v = 1.0 / rho
        T0 = e / sum(y * s.cv_guess() for y, s in zip(Y, self.sp))
        if not (T0 > 0.0):
            T0 = 300.0
        p0 = T0 / (v * sum(y * s.R for y, s in zip(Y, self.sp)))
        T, p = self.solve_tp(v, e, Y, T0, p0)

        def pAt(vt, et):
            Ts, ps = self.solve_tp(vt, et, Y, T, p)
            return ps
        dv = 1e-4 * v
        dpdv = (pAt(v + dv, e) - pAt(v - dv, e)) / (2.0 * dv)
        de = 1e-4 * max(abs(e), 1.0)
        dpde = (pAt(v, e + de) - pAt(v, e - de)) / (2.0 * de)
        c2 = v * v * (p * dpde - dpdv)
        if not (c2 > 0.0):
            raise ValueError("HEM sound speed squared non-positive")
        return T, p, math.sqrt(c2)

    def seed(self, rho, p, Y):
        """Declared (rho, p, Y) -> (T, e): independent inversion."""
        if self.all_ideal():
            RG, cvG = self.ideal_parts(Y)
            T = p / (rho * RG)
            return T, cvG * T
        vTarget = 1.0 / rho

        def f(T):
            return sum(y * s.v_spec(T, p) for y, s in zip(Y, self.sp)) - vTarget
        lo, hi = 1.0, 4000.0
        while f(hi) < 0.0:
            hi *= 2.0
        while f(lo) > 0.0:
            lo *= 0.5
        for _ in range(200):
            mid = 0.5 * (lo + hi)
            if f(mid) > 0.0:
                hi = mid
            else:
                lo = mid
            if hi - lo <= 1e-14 * hi:
                break
        T = 0.5 * (lo + hi)
        e = sum(y * s.e_mass(T, p) for y, s in zip(Y, self.sp))
        return T, e


# declared species (restated from the dicts; a deck edit desynchronises them)
SP_AIR = Species("air", "idealGas", gamma=1.4, molarMass=0.0289644)
SP_HE = Species("helium", "idealGas", gamma=1.6667, molarMass=0.0040026)
SP_CO2 = Species("carbonDioxide", "pengRobinson", Tc=304.128, Pc=7.3773e6,
                 omega=0.2239, M=0.044010, cpA=22.26, cpB=5.981e-2)
SP_FUEL = Species("fuel", "idealGas", gamma=1.4, molarMass=0.029)
SP_OX = Species("oxidiser", "idealGas", gamma=1.4, molarMass=0.029)
SP_PROD = Species("products", "idealGas", gamma=1.4, molarMass=0.029)


# ===========================================================================
# log / VTU parsing and check registry
# ===========================================================================
FAILS = []
NCHECKS = 0


def check(name, ok, detail=""):
    global NCHECKS
    NCHECKS += 1
    if not ok:
        FAILS.append(f"{name} {detail}".strip())


def close(name, got, want, rtol, atol=0.0):
    ok = abs(got - want) <= atol + rtol * abs(want)
    check(name, ok, f"got {got:.12g} want {want:.12g}")


def read_text(path):
    with open(path) as fh:
        return fh.read()


def run(tag, text, timeout=600):
    d = os.path.join(WORK, tag)
    os.makedirs(d, exist_ok=True)
    with open(os.path.join(d, "case.dict"), "w") as fh:
        fh.write(text)
    p = subprocess.run([EXE, "case.dict"], capture_output=True, text=True,
                       cwd=d, timeout=timeout)
    return p.returncode, p.stdout + p.stderr, d


def log_lines(out):
    for line in out.splitlines():
        s = line.strip()
        if s.startswith("[chflow]"):
            s = s[len("[chflow]"):].strip()
        yield s


def parse_start(out):
    for s in log_lines(out):
        m = re.match(r"euler start: cells (\d+) mass (\S+) mom (\S+) energy (\S+)"
                     r" dt (\S+) endTime (\S+) (.+)$", s)
        if m:
            return dict(cells=int(m.group(1)), mass=float(m.group(2)),
                        mom=float(m.group(3)), energy=float(m.group(4)),
                        dt=float(m.group(5)), endTime=float(m.group(6)),
                        tail=m.group(7))
    return None


def parse_euler_rows(out):
    rows = []
    pat = (r"^euler t (\S+) mass (\S+) mom (\S+) energy (\S+) impulse (\S+)"
           r" pmin (\S+) pmax (\S+) cfl (\S+)$")
    for s in log_lines(out):
        m = re.match(pat, s)
        if m:
            rows.append(dict(t=float(m.group(1)), mass=float(m.group(2)),
                             mom=float(m.group(3)), energy=float(m.group(4)),
                             impulse=float(m.group(5)), pmin=float(m.group(6)),
                             pmax=float(m.group(7)), cfl=float(m.group(8))))
    return rows


def parse_mix_rows(out):
    rows = []
    for s in log_lines(out):
        if not s.startswith("mixture t "):
            continue
        tok = s.split()
        d = dict(mY={})
        i = 1
        while i < len(tok):
            if tok[i] == "mY":
                i += 1
                while i + 1 < len(tok):
                    d["mY"][tok[i]] = float(tok[i + 1])
                    i += 2
            else:
                d[tok[i]] = float(tok[i + 1])
                i += 2
        rows.append(d)
    return rows


def parse_species_echo(out):
    ideal = {}
    pr = {}
    for s in log_lines(out):
        m = re.match(r"compressible mixture species: (\S+) eos idealGas gamma (\S+)"
                     r" R (\S+) molarMass (\S+)$", s)
        if m:
            ideal[m.group(1)] = dict(gamma=float(m.group(2)), R=float(m.group(3)),
                                     M=float(m.group(4)))
        m = re.match(r"compressible mixture species: (\S+) eos pengRobinson Tc (\S+)"
                     r" Pc (\S+) omega (\S+) M (\S+) cpA (\S+) cpB (\S+)$", s)
        if m:
            pr[m.group(1)] = dict(Tc=float(m.group(2)), Pc=float(m.group(3)),
                                  omega=float(m.group(4)), M=float(m.group(5)),
                                  cpA=float(m.group(6)), cpB=float(m.group(7)))
    return ideal, pr


def read_vtu(path):
    txt = read_text(path)
    ncell = int(re.search(r'<Piece\b[^>]*\bNumberOfCells="(\d+)"', txt).group(1))
    out = {}
    names = []
    for m in re.finditer(r"<DataArray\b([^>]*)>(.*?)</DataArray>", txt, re.S):
        attrs, body = m.group(1), m.group(2)
        nm = re.search(r'\bName="([^"]+)"', attrs)
        if not nm or "Float64" not in attrs:
            continue
        name = nm.group(1)
        vals = [float(x) for x in body.split()]
        names.append(name)
        if name == "U":
            out["U"] = [tuple(vals[3 * i:3 * i + 3]) for i in range(ncell)]
        else:
            out[name] = vals
    out["_names"] = names
    return ncell, out


def useful_fields_ok(label, path, n_expected, want, forbid=()):
    exists = os.path.exists(path)
    check(f"{label}: VTU written", exists)
    if not exists:
        return None
    n, f = read_vtu(path)
    check(f"{label}: VTU cell count", n == n_expected, f"got {n}")
    for k in want:
        check(f"{label}: VTU has {k}", k in f)
    for k in forbid:
        check(f"{label}: VTU omits {k}", k not in f)
    return n, f


def ideal_closure_errors(n, f, specs):
    """All-ideal closed form re-derived from written (rho, T, Y)."""
    names = ["Y_" + s.name for s in specs]
    maxp = maxc = maxsum = 0.0
    minY, maxY = 1.0, 0.0
    for i in range(n):
        Y = [f[k][i] for k in names]
        for y in Y:
            minY = min(minY, y)
            maxY = max(maxY, y)
        maxsum = max(maxsum, abs(sum(Y) - 1.0))
        RG = sum(y * s.R for y, s in zip(Y, specs))
        cvG = sum(y * s.R / (s.gamma - 1.0) for y, s in zip(Y, specs))
        rho, T = f["rho"][i], f["T"][i]
        p_ind = rho * RG * T
        c_ind = math.sqrt((1.0 + RG / cvG) * p_ind / rho)
        maxp = max(maxp, abs(p_ind - f["p"][i]) / f["p"][i])
        maxc = max(maxc, abs(c_ind - f["c"][i]) / f["c"][i])
    return maxp, maxc, maxsum, minY, maxY


def fail_if(label, cond_ok, detail=""):
    check(label, cond_ok, detail)


def refuse(name, text, needle):
    rc, out, _ = run("r_" + re.sub(r"[^A-Za-z0-9_]", "_", name)[:40], text)
    check(f"refuse {name}", rc != 0 and needle in out,
          f"rc={rc} needle='{needle}'")


def find_block(text, key):
    m = re.search(r"\b" + key + r"\s*\{", text)
    if not m:
        return None
    s = m.end() - 1
    depth = 0
    i = s
    while i < len(text):
        if text[i] == "{":
            depth += 1
        elif text[i] == "}":
            depth -= 1
            if depth == 0:
                end = i + 1
                while end < len(text) and text[end] in ";\n \t":
                    end += 1
                return m.start(), s, end
        i += 1
    raise SystemExit(f"unbalanced block {key}")


def replace_block_body(text, key, body):
    loc = find_block(text, key)
    if not loc:
        raise SystemExit(f"missing block {key}")
    return text[:loc[1]] + "{\n" + body + "\n}" + text[loc[2]:]


def strip_comments(text):
    return "\n".join(l.split("//")[0] for l in text.splitlines())


WORK = tempfile.mkdtemp(prefix="chflow-multiphase-")


# ===========================================================================
# 1. case.dict -- two ideal gases across a diaphragm
# ===========================================================================
def check_case_double_gas():
    src = read_text(os.path.join(CASES, "case.dict"))
    rc, out, d = run("doublegas", src)
    check("doublegas: runs", rc == 0, out[-300:])
    if rc != 0:
        return

    st = parse_start(out)
    check("doublegas: start line", st is not None)
    if st:
        check("doublegas: cells 400", st["cells"] == 400, str(st["cells"]))
        check("doublegas: start tail mixture species 2",
              st["tail"] == "mixture species 2", st["tail"])
        check("doublegas: dt 1e-6 endTime 2.4e-4",
              st["dt"] == 1e-6 and st["endTime"] == 2.4e-4)
        check("doublegas: start mass exact",
              abs(st["mass"] - 0.000182228) < 1e-12, f"{st['mass']:.12g}")
        check("doublegas: start mom 0 energy 44.9996250187",
              st["mom"] == 0.0 and abs(st["energy"] - 44.9996250187) < 1e-9)
    check("doublegas: mixture echo flags",
          "compressible mixture: species 2 ideal true reacting false" in out)
    check("doublegas: no reaction echo",
          "compressible reaction:" not in out
          and "compressible mixture region:" not in out)
    ideal, pr = parse_species_echo(out)
    check("doublegas: two ideal species echoed",
          set(ideal) == {"air", "helium"} and not pr, str(ideal))
    if "air" in ideal:
        close("doublegas: air gamma", ideal["air"]["gamma"], 1.4, 1e-12)
        close("doublegas: air R", ideal["air"]["R"], RGAS / 0.0289644, 1e-9)
        close("doublegas: air M", ideal["air"]["M"], 0.0289644, 1e-12)
    if "helium" in ideal:
        close("doublegas: helium gamma", ideal["helium"]["gamma"], 1.6667, 1e-12)
        close("doublegas: helium R", ideal["helium"]["R"], RGAS / 0.0040026, 1e-9)
        close("doublegas: helium M", ideal["helium"]["M"], 0.0040026, 1e-12)

    rows = parse_euler_rows(out)
    mixes = parse_mix_rows(out)
    check("doublegas: 12 frames", len(rows) == 12 and len(mixes) == 12,
          f"{len(rows)}/{len(mixes)}")
    m0 = st["mass"] if st else 1.0
    e0 = st["energy"] if st else 1.0
    # declared geometry: 1 x 0.01 x 0.01 m, 400 cells, diaphragm 0.5
    vc = (1.0 / 400.0) * 0.01 * 0.01
    want_air = 200 * vc * 3.4841
    want_he = 200 * vc * 0.16046
    for k, (r, mx) in enumerate(zip(rows, mixes)):
        close(f"doublegas: frame {k} mass", r["mass"], m0, 1e-12)
        check(f"doublegas: frame {k} mom+impulse",
              abs(r["mom"] + r["impulse"]) <= 1e-9 * max(abs(r["impulse"]), 1e-12),
              f"{r['mom']} {r['impulse']}")
        close(f"doublegas: frame {k} energy", r["energy"], e0, 1e-12)
        check(f"doublegas: frame {k} p bounds",
              99999.0 <= r["pmin"] <= r["pmax"] <= 300001.0,
              f"{r['pmin']}..{r['pmax']}")
        check(f"doublegas: frame {k} cfl<=1", r["cfl"] <= 1.0 + 1e-12)
        check(f"doublegas: frame {k} T positive",
          mx["Tmin"] > 0.0 and mx["Tmax"] > 0.0 and 200.0 < mx["Tmean"] < 400.0)
        check(f"doublegas: frame {k} Y bounded",
              0.0 <= mx["Ymin"] <= mx["Ymax"] <= 1.0)
        check(f"doublegas: frame {k} species totals",
              abs(mx["mY"]["air"] - want_air) <= 1e-12 * want_air
              and abs(mx["mY"]["helium"] - want_he) <= 1e-12 * want_he
              and abs(mx["mY"]["air"] + mx["mY"]["helium"] - m0) <= 1e-12 * m0,
              f"{mx['mY']}")

    path = os.path.join(d, "compressibleMultiphase.vtu")
    res = useful_fields_ok("doublegas", path, 400,
                           ["rho", "p", "U", "T", "c", "Y_air", "Y_helium"],
                           forbid=[])
    if not res:
        return
    n, f = res
    mp, mc, msum, minY, maxY = ideal_closure_errors(n, f, [SP_AIR, SP_HE])
    check("doublegas: p re-derived from closed-form mixture (1e-8)",
          mp < 1e-8, f"{mp:.3g}")
    check("doublegas: c re-derived from closed-form mixture (1e-8)",
          mc < 1e-8, f"{mc:.3g}")
    check("doublegas: Y bounded and sum to 1",
          0.0 <= minY and maxY <= 1.0 and msum < 1e-12, f"{minY} {maxY} {msum}")
    print(f"  doublegas closure: p {mp:.3g} c {mc:.3g} sumY {msum:.3g}")

    # --- exact two-gas Riemann problem solved independently ---
    gL, rL, pL = 1.4, 3.4841, 3.0e5
    gR, rR, pR = 1.6667, 0.16046, 1.0e5
    cL = math.sqrt(gL * pL / rL)
    cR = math.sqrt(gR * pR / rR)

    def flux(p, g, r, pk, ck):
        if p > pk:
            A = 2.0 / ((g + 1.0) * r)
            B = (g - 1.0) / (g + 1.0) * pk
            return (p - pk) * math.sqrt(A / (p + B))
        return 2.0 * ck / (g - 1.0) * ((p / pk) ** ((g - 1.0) / (2.0 * g)) - 1.0)
    lo, hi = 1e-6, 1e8
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if flux(mid, gL, rL, pL, cL) + flux(mid, gR, rR, pR, cR) > 0.0:
            hi = mid
        else:
            lo = mid
    pstar = 0.5 * (lo + hi)
    ustar = 0.5 * (flux(pstar, gR, rR, pR, cR) - flux(pstar, gL, rL, pL, cL))
    SR = cR * math.sqrt((gR + 1.0) / (2.0 * gR) * pstar / pR
                        + (gR - 1.0) / (2.0 * gR))
    t = 2.4e-4
    x0 = 0.5
    xshock = x0 + SR * t
    xcontact = x0 + ustar * t
    check("doublegas: exact Riemann star pressure",
          abs(pstar - 134687.675806) < 1e-3, f"{pstar:.6f}")
    check("doublegas: exact Riemann star velocity",
          abs(ustar - 187.664770) < 1e-4, f"{ustar:.6f}")
    check("doublegas: exact shock speed/position",
          abs(SR - 1151.928872) < 1e-3 and abs(xshock - 0.776463) < 1e-4,
          f"{SR:.6f} {xshock:.6f}")

    dx = 1.0 / n
    band = [i for i in range(n) if 0.62 <= (i + 0.5) * dx <= 0.72]
    pband = sum(f["p"][i] for i in band) / len(band)
    uband = sum(f["U"][i][0] for i in band) / len(band)
    rband = sum(f["rho"][i] for i in band) / len(band)
    rhoSR = rR * ((pstar / pR + (gR - 1.0) / (gR + 1.0))
                  / ((gR - 1.0) / (gR + 1.0) * (pstar / pR) + 1.0))
    check("doublegas: star plateau p within 1.5% of exact p*",
          abs(pband - pstar) <= 0.015 * pstar, f"{pband:.2f} vs {pstar:.2f}")
    check("doublegas: star plateau u within 2% of exact u*",
          abs(uband - ustar) <= 0.02 * ustar, f"{uband:.3f} vs {ustar:.3f}")
    check("doublegas: star plateau rho within 1% of exact rho*_R",
          abs(rband - rhoSR) <= 0.01 * rhoSR, f"{rband:.5f} vs {rhoSR:.5f}")

    xcon = None
    for i in range(n - 1):
        if f["Y_air"][i] > 0.5 >= f["Y_air"][i + 1]:
            frac = (f["Y_air"][i] - 0.5) / (f["Y_air"][i] - f["Y_air"][i + 1])
            xcon = (i + 0.5 + frac) * dx
            break
    check("doublegas: contact position from Y_air=0.5",
          xcon is not None and abs(xcon - xcontact) <= 0.03,
          f"{xcon} vs {xcontact:.4f}")
    xsh = None
    for i in range(n - 2, 0, -1):
        if f["p"][i] >= 120000.0 > f["p"][i + 1]:
            frac = (f["p"][i] - 120000.0) / (f["p"][i] - f["p"][i + 1])
            xsh = (i + 0.5 + frac) * dx
            break
    check("doublegas: shock position from p=120 kPa",
          xsh is not None and abs(xsh - xshock) <= 0.03,
          f"{xsh} vs {xshock:.4f}")

    # far-field states untouched, and the contact jumps the light gas in
    left_idx = [i for i in range(n) if (i + 0.5) * dx < 0.25]
    right_idx = [i for i in range(n) if (i + 0.5) * dx > 0.90]
    check("doublegas: far left state untouched",
          all(abs(f["rho"][i] - rL) < 1e-9 * rL
              and abs(f["p"][i] - pL) < 1e-9 * pL
              and abs(f["U"][i][0]) < 1e-8
              and abs(f["Y_air"][i] - 1.0) < 1e-9
              and abs(f["Y_helium"][i]) < 1e-9 for i in left_idx))
    check("doublegas: far right state untouched",
          all(abs(f["rho"][i] - rR) < 1e-9 * rR
              and abs(f["p"][i] - pR) < 1e-9 * pR
              and abs(f["U"][i][0]) < 1e-8
              and abs(f["Y_helium"][i] - 1.0) < 1e-9
              and abs(f["Y_air"][i]) < 1e-9 for i in right_idx))

    # VTU-integrated totals against the report
    mass_v = sum(rr * vc for rr in f["rho"])
    close("doublegas: VTU mass matches start", mass_v, m0, 1e-9)
    eng_v = 0.0
    he_v = 0.0
    for i in range(n):
        Y = [f["Y_air"][i], f["Y_helium"][i]]
        RG, cvG = SP_AIR.R * Y[0] + SP_HE.R * Y[1], \
            Y[0] * SP_AIR.R / 0.4 + Y[1] * SP_HE.R / 0.6667
        e = cvG * f["T"][i]
        ux, uy, uz = f["U"][i]
        eng_v += f["rho"][i] * (e + 0.5 * (ux * ux + uy * uy + uz * uz)) * vc
        he_v += f["rho"][i] * Y[1] * vc
    close("doublegas: VTU energy matches final report", eng_v, rows[-1]["energy"], 1e-8)
    close("doublegas: VTU helium mass matches", he_v, want_he, 1e-9)


# ===========================================================================
# 2. PR species: standing `eos{ pengRobinson }` vs `mixture{}`
# ===========================================================================
def check_pr_twin():
    src_pure = read_text(os.path.join(CASES, "casePrSpecies.dict"))
    src_mix = read_text(os.path.join(CASES, "casePrSpeciesMixture.dict"))
    rc1, out1, d1 = run("prPure", src_pure)
    rc2, out2, d2 = run("prMix", src_mix)
    check("prTwin: both decks run", rc1 == 0 and rc2 == 0,
          f"{rc1} {out1[-200:]} {rc2} {out2[-200:]}")
    if rc1 != 0 or rc2 != 0:
        return
    st1 = parse_start(out1)
    st2 = parse_start(out2)
    check("prTwin: pure deck start says eos pengRobinson",
          st1 is not None and st1["tail"] == "eos pengRobinson",
          st1["tail"] if st1 else "none")
    check("prTwin: mixture deck start says mixture species 1",
          st2 is not None and st2["tail"] == "mixture species 1",
          st2["tail"] if st2 else "none")
    check("prTwin: pure deck has no mixture echo",
          "compressible mixture" not in out1 and "mixture t " not in out1)
    check("prTwin: mixture echo flags",
          "compressible mixture: species 1 ideal false reacting false" in out2)
    ideal, pr = parse_species_echo(out2)
    check("prTwin: PR species echoed", set(pr) == {"carbonDioxide"} and not ideal)
    if "carbonDioxide" in pr:
        e = pr["carbonDioxide"]
        close("prTwin: Tc echo", e["Tc"], 304.128, 1e-12)
        close("prTwin: Pc echo", e["Pc"], 7.3773e6, 1e-12)
        close("prTwin: omega echo", e["omega"], 0.2239, 1e-12)
        close("prTwin: M echo", e["M"], 0.044010, 1e-12)
        close("prTwin: cpA echo", e["cpA"], 22.26, 1e-12)
        close("prTwin: cpB echo", e["cpB"], 5.981e-2, 1e-12)
    rows = parse_euler_rows(out2)
    mixes = parse_mix_rows(out2)
    check("prTwin: 5 frames", len(rows) == 5 and len(mixes) == 5,
          f"{len(rows)}/{len(mixes)}")
    m0 = st2["mass"] if st2 else 0.0
    want_m = (40 * (1.0 / 80.0) * 0.01 * 0.01 * 18.0
              + 40 * (1.0 / 80.0) * 0.01 * 0.01 * 1.8)
    close("prTwin: start mass exact", m0, want_m, 1e-12)
    for k, (r, mx) in enumerate(zip(rows, mixes)):
        close(f"prTwin: frame {k} mass", r["mass"], m0, 1e-12)
        check(f"prTwin: frame {k} mom+impulse",
              abs(r["mom"] + r["impulse"]) <= 1e-9 * max(abs(r["impulse"]), 1e-12))
        close(f"prTwin: frame {k} energy constant", r["energy"], rows[0]["energy"], 1e-12)
        check(f"prTwin: frame {k} cfl<=1", r["cfl"] <= 1.0 + 1e-12)
        check(f"prTwin: frame {k} Y pure CO2",
              abs(mx["mY"]["carbonDioxide"] - m0) <= 1e-12 * m0
              and mx["Ymin"] == 1.0 and mx["Ymax"] == 1.0,
              f"{mx['mY']} {mx['Ymin']} {mx['Ymax']}")

    p1 = os.path.join(d1, "casePrSpecies.vtu")
    p2 = os.path.join(d2, "casePrSpeciesMixture.vtu")
    r1 = useful_fields_ok("prTwin pure", p1, 80, ["rho", "p", "U"])
    r2 = useful_fields_ok("prTwin mixture", p2, 80,
                          ["rho", "p", "U", "T", "c", "Y_carbonDioxide"])
    if not r1 or not r2:
        return
    _, f1 = r1
    _, f2 = r2
    check("prTwin: pure arm has no Y_* fields",
          not any(name.startswith("Y_") for name in f1["_names"]),
          str(f1["_names"]))
    maxd = {}
    for k in ("rho", "p", "T", "c"):
        maxd[k] = max(abs(a - b) / max(abs(b), 1e-30)
                      for a, b in zip(f1[k], f2[k]))
        check(f"prTwin: {k} matches pure PR arm (1e-7)", maxd[k] < 1e-7,
              f"{maxd[k]:.3g}")
    du = max(max(abs(a[j] - b[j]) for j in range(3))
             for a, b in zip(f1["U"], f2["U"]))
    check("prTwin: U matches pure PR arm (1e-5 abs)", du < 1e-5, f"{du:.3g}")
    print("  prTwin max rel diff: " + " ".join(f"{k} {v:.3g}" for k, v in maxd.items())
          + f" dU {du:.3g}")


# ===========================================================================
# 3. caseMixedHem -- air (ideal) + CO2 (PR) HEM mixture
# ===========================================================================
def check_mixed_hem():
    src = read_text(os.path.join(CASES, "caseMixedHem.dict"))
    rc, out, d = run("mixedhem", src)
    check("mixedhem: runs", rc == 0, out[-300:])
    if rc != 0:
        return
    st = parse_start(out)
    rows = parse_euler_rows(out)
    mixes = parse_mix_rows(out)
    check("mixedhem: start tail mixture species 2",
          st is not None and st["tail"] == "mixture species 2")
    check("mixedhem: echo flags",
          "compressible mixture: species 2 ideal false reacting false" in out)
    ideal, pr = parse_species_echo(out)
    check("mixedhem: species mix echoed",
          set(ideal) == {"air"} and set(pr) == {"carbonDioxide"})
    check("mixedhem: 6 frames", len(rows) == 6 and len(mixes) == 6,
          f"{len(rows)}/{len(mixes)}")
    V = (1.0 / 60.0) * 0.01 * 0.01
    want_air = 30 * V * 3.5
    want_co2 = 30 * V * 1.8
    m0 = st["mass"] if st else 0.0
    close("mixedhem: start mass", m0, want_air + want_co2, 1e-12)

    # independent seeded start energy: air ideal + CO2 PR at (rho, p)
    mixL = Mixture([SP_AIR])
    mixR = Mixture([SP_CO2])
    TL, eL = mixL.seed(3.5, 3.0e5, [1.0])
    TR, eR = mixR.seed(1.8, 1.0e5, [1.0])
    E0 = (30 * V * 3.5) * eL + (30 * V * 1.8) * eR
    close("mixedhem: seeded start energy", st["energy"], E0, 1e-8)
    close("mixedhem: seeded left T", TL, 3.0e5 / (3.5 * SP_AIR.R), 1e-12)

    for k, (r, mx) in enumerate(zip(rows, mixes)):
        close(f"mixedhem: frame {k} mass", r["mass"], m0, 1e-12)
        check(f"mixedhem: frame {k} mom+impulse",
              abs(r["mom"] + r["impulse"]) <= 1e-9 * max(abs(r["impulse"]), 1e-12))
        close(f"mixedhem: frame {k} energy", r["energy"], st["energy"], 1e-12)
        check(f"mixedhem: frame {k} cfl<=1", r["cfl"] <= 1.0 + 1e-12)
        check(f"mixedhem: frame {k} T positive",
              mx["Tmin"] > 0.0 and mx["Tmax"] >= mx["Tmin"])
        check(f"mixedhem: frame {k} Y bounded",
              0.0 <= mx["Ymin"] <= mx["Ymax"] <= 1.0)
        check(f"mixedhem: frame {k} species masses",
              abs(mx["mY"]["air"] - want_air) <= 1e-12 * want_air
              and abs(mx["mY"]["carbonDioxide"] - want_co2) <= 1e-12 * want_co2)

    path = os.path.join(d, "caseMixedHem.vtu")
    res = useful_fields_ok("mixedhem", path, 60,
                           ["rho", "p", "U", "T", "c", "Y_air", "Y_carbonDioxide"])
    if not res:
        return
    n, f = res
    mix = Mixture([SP_AIR, SP_CO2])
    maxv = maxTP = maxc = 0.0
    maxsum = 0.0
    minY = 1.0
    maxY = 0.0
    n_mixed = 0
    eng_v = 0.0
    for i in range(n):
        Y = [f["Y_air"][i], f["Y_carbonDioxide"][i]]
        minY = min(minY, min(Y))
        maxY = max(maxY, max(Y))
        maxsum = max(maxsum, abs(sum(Y) - 1.0))
        if Y[0] > 1e-6 and Y[1] > 1e-6:
            n_mixed += 1
        rho, p, T, c = f["rho"][i], f["p"][i], f["T"][i], f["c"][i]
        check(f"mixedhem: cell {i} positive",
              rho > 0 and p > 0 and T > 0 and c > 0)
        v_ind, e_ind = mix.v_e(Y, T, p)
        maxv = max(maxv, abs(v_ind - 1.0 / rho) / (1.0 / rho))
        Ts, ps = mix.solve_tp(1.0 / rho, e_ind, Y, T, p)
        maxTP = max(maxTP, abs(Ts - T) / T, abs(ps - p) / p)
        _, _, c_ind = mix.state(rho, e_ind, Y)
        maxc = max(maxc, abs(c_ind - c) / c)
        ux, uy, uz = f["U"][i]
        eng_v += rho * (e_ind + 0.5 * (ux * ux + uy * uy + uz * uz)) * V
    check("mixedhem: Y bounded and sum to 1",
          0.0 <= minY and maxY <= 1.0 and maxsum < 1e-12,
          f"{minY} {maxY} {maxsum:.3g}")
    check("mixedhem: contact carries mixed cells", n_mixed >= 1, str(n_mixed))
    check("mixedhem: v(T,p,Y) == 1/rho (1e-9)", maxv < 1e-9, f"{maxv:.3g}")
    check("mixedhem: (v,e)->(T,p) re-solve (1e-8)", maxTP < 1e-8, f"{maxTP:.3g}")
    check("mixedhem: sound speed re-derived (1e-6)", maxc < 1e-6, f"{maxc:.3g}")
    check("mixedhem: VTU energy matches final report",
          abs(eng_v - rows[-1]["energy"]) <= 1e-8 * abs(rows[-1]["energy"]),
          f"{eng_v:.9g} vs {rows[-1]['energy']:.9g}")
    mass_v = sum(rr * V for rr in f["rho"])
    close("mixedhem: VTU mass matches start", mass_v, m0, 1e-9)
    print(f"  mixedhem closure: v {maxv:.3g} T/p {maxTP:.3g} c {maxc:.3g} "
          f"mixed cells {n_mixed}")


# ===========================================================================
# 4. caseIgnition -- homogeneous constant-volume ignition on rk2
# ===========================================================================
def check_ignition():
    src = read_text(os.path.join(CASES, "caseIgnition.dict"))
    rc, out, d = run("ignition", src)
    check("ignition: runs", rc == 0, out[-300:])
    if rc != 0:
        return
    st = parse_start(out)
    rows = parse_euler_rows(out)
    mixes = parse_mix_rows(out)
    check("ignition: start tail mixture species 3",
          st is not None and st["tail"] == "mixture species 3")
    check("ignition: echo flags",
          "compressible mixture: species 3 ideal true reacting true" in out)
    check("ignition: reaction echo",
          "compressible reaction: fuel fuel oxidiser oxidiser product products"
          " A 200000 Ea 20000 s 4 q 8000000" in out, "reaction line")
    ideal, pr = parse_species_echo(out)
    check("ignition: three ideal species",
          set(ideal) == {"fuel", "oxidiser", "products"} and not pr)
    for nm in ("fuel", "oxidiser", "products"):
        if nm in ideal:
            close(f"ignition: {nm} R", ideal[nm]["R"], RGAS / 0.029, 1e-12)
            close(f"ignition: {nm} M", ideal[nm]["M"], 0.029, 1e-12)
    check("ignition: 10 frames", len(rows) == 10 and len(mixes) == 10,
          f"{len(rows)}/{len(mixes)}")

    R = RGAS / 0.029
    cv = R / 0.4
    rho0 = 0.69758
    p0 = 2.0e5
    T0 = p0 / (rho0 * R)
    A, Ea, s, q = 2.0e5, 2.0e4, 4.0, 8.0e6
    Yf0, Yo0 = 0.2, 0.8
    m0 = st["mass"]
    V = 0.08 * 0.01 * 0.01 / 8.0
    close("ignition: start mass exact", m0, rho0 * 8.0 * V, 1e-12)

    def rhs(Yf, Yo, T):
        om = A * rho0 * rho0 * Yf * Yo * math.exp(-Ea / (RGAS * T))
        return -om / rho0, -s * om / rho0, q * om / (rho0 * cv)

    def rk4(Yf, Yo, T, dt, n):
        for _ in range(n):
            a1, b1, c1 = rhs(Yf, Yo, T)
            a2, b2, c2 = rhs(Yf + 0.5 * dt * a1, Yo + 0.5 * dt * b1, T + 0.5 * dt * c1)
            a3, b3, c3 = rhs(Yf + 0.5 * dt * a2, Yo + 0.5 * dt * b2, T + 0.5 * dt * c2)
            a4, b4, c4 = rhs(Yf + dt * a3, Yo + dt * b3, T + dt * c3)
            Yf += dt / 6.0 * (a1 + 2 * a2 + 2 * a3 + a4)
            Yo += dt / 6.0 * (b1 + 2 * b2 + 2 * b3 + b4)
            T += dt / 6.0 * (c1 + 2 * c2 + 2 * c3 + c4)
        return Yf, Yo, T

    m_fuel0 = Yf0 * m0
    inv0 = st["energy"] + q * m_fuel0
    mxT = mxY = mxInv = mxSto = 0.0
    dt = 2.0e-7
    for k, (r, mx) in enumerate(zip(rows, mixes)):
        t = mx["t"]
        close(f"ignition: frame {k} euler/mixture times agree", r["t"], t, 1e-12)
        Yf, Yo, T = rk4(Yf0, Yo0, T0, dt, round(t / dt))
        mf = mx["mY"]["fuel"]
        mo = mx["mY"]["oxidiser"]
        mp = mx["mY"]["products"]
        check(f"ignition: frame {k} uniform T",
              abs(mx["Tmin"] - mx["Tmean"]) <= 1e-12 * mx["Tmean"]
              and abs(mx["Tmax"] - mx["Tmean"]) <= 1e-12 * mx["Tmean"])
        mxT = max(mxT, abs(mx["Tmean"] - T) / T)
        mxY = max(mxY, abs(mf / m0 - Yf), abs(mo / m0 - Yo))
        check(f"ignition: frame {k} species total mass",
              abs(mf + mo + mp - m0) <= 1e-12 * m0)
        check(f"ignition: frame {k} Y bounds",
              0.0 <= mx["Ymin"] <= mx["Ymax"] <= 1.0)
        inv = r["energy"] + q * mf
        mxInv = max(mxInv, abs(inv - inv0) / inv0)
        sto1 = (mo - s * mf)
        sto2 = (mp - (1.0 + s) * (m_fuel0 - mf))
        mxSto = max(mxSto, abs(sto1) / m0, abs(sto2) / m0)
    check("ignition: Tmean matches independent RK4 (1e-5 rel)", mxT < 1e-5, f"{mxT:.3g}")
    check("ignition: Y matches independent RK4 (1e-5 abs)", mxY < 1e-5, f"{mxY:.3g}")
    check("ignition: E + q m_fuel invariant (1e-9 rel)", mxInv < 1e-9, f"{mxInv:.3g}")
    check("ignition: stoichiometric invariants constant", mxSto < 1e-9, f"{mxSto:.3g}")
    print(f"  ignition: vs RK4 T {mxT:.3g} Y {mxY:.3g} inv {mxInv:.3g} "
          f"stoich {mxSto:.3g}")

    path = os.path.join(d, "caseIgnition.vtu")
    res = useful_fields_ok("ignition", path, 8,
                           ["rho", "p", "U", "T", "c", "Y_fuel", "Y_oxidiser",
                            "Y_products"])
    if res:
        n, f = res
        mp, mc, msum, minY, maxY = ideal_closure_errors(
            n, f, [SP_FUEL, SP_OX, SP_PROD])
        check("ignition: p/c re-derived from closed-form mixture (1e-8)",
              mp < 1e-8 and mc < 1e-8, f"p {mp:.3g} c {mc:.3g}")
        check("ignition: VTU Y bounded and sum to 1",
              0.0 <= minY and maxY <= 1.0 and msum < 1e-12)
        last = mixes[-1]
        check("ignition: VTU T matches final frame",
              all(abs(f["T"][i] - last["Tmean"]) <= 1e-8 * last["Tmean"]
                  for i in range(n)))
        # VTU-integrated total E + q m_fuel against the start invariant
        ev = q * sum(f["rho"][i] * f["Y_fuel"][i] * V for i in range(n))
        for i in range(n):
            Y = [f["Y_fuel"][i], f["Y_oxidiser"][i], f["Y_products"][i]]
            cvG = sum(y * SP_FUEL.R / 0.4 for y in Y)
            ux, uy, uz = f["U"][i]
            ev += f["rho"][i] * (cvG * f["T"][i]
                                 + 0.5 * (ux * ux + uy * uy + uz * uz)) * V
        close("ignition: VTU E+q m_fuel matches start invariant", ev, inv0, 1e-8)

    # dt halving: rk2 temporal order ~2
    src_h = re.sub(r"dt\s+[0-9.eE+-]+;", "dt 1.0e-7;", src)
    src_h = re.sub(r"reportEvery\s+\d+;", "reportEvery 200;", src_h)
    rc2, out2, _ = run("ignitionHalf", src_h)
    check("ignition: halved-dt run", rc2 == 0, out2[-200:])
    if rc2 == 0:
        mixes2 = parse_mix_rows(out2)
        rows2 = parse_euler_rows(out2)
        check("ignition: halved-dt 10 frames",
              len(mixes2) == 10 and len(rows2) == 10)
        if mixes2:
            Yf, Yo, Tref = rk4(Yf0, Yo0, T0, 2.0e-7, 1000)
            e_full = abs(mixes[-1]["Tmean"] - Tref)
            e_half = abs(mixes2[-1]["Tmean"] - Tref)
            check("ignition: halving dt lowers RK4 error",
                  e_half < e_full, f"full {e_full:.3e} half {e_half:.3e}")
            ratio = e_full / e_half if e_half > 0 else float("nan")
            check("ignition: rk2 error ratio ~4 under dt halving",
                  2.5 <= ratio <= 6.0, f"ratio {ratio:.3f}")


# ===========================================================================
# 5. caseReactionShock -- one-step reaction shock (CJ detonation)
# ===========================================================================
def cj_detonation(rho1, p1, gamma, R, qtotal):
    """Independent CJ solve: Rankine-Hugoniot + sonic condition w2 = c2."""
    e1 = p1 / (rho1 * (gamma - 1.0))
    v1 = 1.0 / rho1

    def residual(r):
        # r = rho1/rho2 = v2/v1
        den = 1.0 - gamma * (1.0 - r) / r
        if den <= 0.0:
            return None
        p2 = p1 / den
        v2 = v1 * r
        a2 = math.sqrt(gamma * p2 * v2)
        D = a2 / r
        w = a2
        lhs = e1 + p1 * v1 + 0.5 * D * D + qtotal
        rhs = p2 * v2 / (gamma - 1.0) + p2 * v2 + 0.5 * w * w
        return lhs - rhs, D, p2, v2, a2
    lo = gamma / (gamma + 1.0) + 1e-9
    hi = 0.999
    rlo = residual(lo)
    rhi = residual(hi)
    # find sign change
    if rlo[0] * rhi[0] > 0:
        raise ValueError("no CJ bracket")
    a, b = lo, hi
    for _ in range(200):
        mid = 0.5 * (a + b)
        rm = residual(mid)
        if rlo[0] * rm[0] <= 0:
            b = mid
        else:
            a, rlo = mid, rm
    rr = residual(0.5 * (a + b))
    _, D, p2, v2, a2 = rr
    rho2 = 1.0 / v2
    u2 = D * (1.0 - (rho1 / rho2))
    return dict(D=D, p2=p2, rho2=rho2, T2=p2 / (rho2 * R), u2=u2, a2=a2,
                w=a2)


def front_crossing(f, n, dx, level=0.5):
    """Rightmost Y_products crossing of `level` (front of the reaction zone)."""
    for i in range(n - 2, -1, -1):
        y0, y1 = f["Y_products"][i], f["Y_products"][i + 1]
        if y0 > level >= y1:
            frac = (y0 - level) / (y0 - y1)
            return (i + 0.5 + frac) * dx
    return None


def check_reaction_shock():
    src = read_text(os.path.join(CASES, "caseReactionShock.dict"))
    rc, out, d = run("rs", src)
    check("rshock: runs", rc == 0, out[-300:])
    if rc != 0:
        return
    st = parse_start(out)
    rows = parse_euler_rows(out)
    mixes = parse_mix_rows(out)
    check("rshock: start tail mixture species 3",
          st is not None and st["tail"] == "mixture species 3")
    check("rshock: echo flags",
          "compressible mixture: species 3 ideal true reacting true" in out)
    check("rshock: reaction echo",
          "compressible reaction: fuel fuel oxidiser oxidiser product products"
          " A 1000000000 Ea 125600 s 4 q 8000000" in out, "reaction line")
    check("rshock: 30 frames", len(rows) == 30 and len(mixes) == 30,
          f"{len(rows)}/{len(mixes)}")

    R = RGAS / 0.029
    gamma = 1.4
    q = 8.0e6
    s = 4.0
    V = (1.0 / 400.0) * 0.01 * 0.01
    rhoL, pL = 5.0, 5.734e6
    rhoR, pR = 1.1627, 1.0e5
    m0 = st["mass"]
    close("rshock: start mass", m0, V * (40 * rhoL + 360 * rhoR), 1e-12)
    mf0 = 360 * V * rhoR * 0.2
    mo0 = 360 * V * rhoR * 0.8
    mp0 = 40 * V * rhoL
    inv0 = st["energy"] + q * mf0
    mxe = mxinv = mxsto = 0.0
    for k, (r, mx) in enumerate(zip(rows, mixes)):
        close(f"rshock: frame {k} mass", r["mass"], m0, 1e-12)
        check(f"rshock: frame {k} mom+impulse",
              abs(r["mom"] + r["impulse"]) <= 1e-9 * max(abs(r["impulse"]), 1e-12))
        check(f"rshock: frame {k} p bounds",
              99999.0 <= r["pmin"] <= r["pmax"] <= 5.734e6 * 1.000001,
              f"{r['pmin']}..{r['pmax']}")
        check(f"rshock: frame {k} cfl<=1", r["cfl"] <= 1.0 + 1e-12)
        check(f"rshock: frame {k} Y bounds",
              0.0 <= mx["Ymin"] <= mx["Ymax"] <= 1.0)
        check(f"rshock: frame {k} T positive and cold ahead",
              mx["Tmax"] > 300.0 and 290.0 < mx["Tmin"] < 310.0,
              f"{mx['Tmin']} {mx['Tmax']}")
        mf, mo, mp = mx["mY"]["fuel"], mx["mY"]["oxidiser"], mx["mY"]["products"]
        check(f"rshock: frame {k} species total mass",
              abs(mf + mo + mp - m0) <= 1e-10 * m0)
        inv = r["energy"] + q * mf
        mxinv = max(mxinv, abs(inv - inv0) / inv0)
        sto1 = (mo - s * mf) - (mo0 - s * mf0)
        sto2 = (mp - (1.0 + s) * (mf0 - mf)) - mp0
        mxsto = max(mxsto, abs(sto1) / m0, abs(sto2) / m0)
    check("rshock: E + q m_fuel invariant (1e-9 rel)", mxinv < 1e-9, f"{mxinv:.3g}")
    check("rshock: stoichiometric invariants constant", mxsto < 1e-9, f"{mxsto:.3g}")
    print(f"  rshock: inv {mxinv:.3g} stoich {mxsto:.3g}")

    path = os.path.join(d, "caseReactionShock.vtu")
    res = useful_fields_ok("rshock", path, 400,
                           ["rho", "p", "U", "T", "c", "Y_fuel", "Y_oxidiser",
                            "Y_products"])
    if not res:
        return
    n, f = res
    mp, mc, msum, minY, maxY = ideal_closure_errors(
        n, f, [SP_FUEL, SP_OX, SP_PROD])
    check("rshock: p/c re-derived from closed-form mixture (1e-8)",
          mp < 1e-8 and mc < 1e-8, f"p {mp:.3g} c {mc:.3g}")
    check("rshock: VTU Y bounded and sum to 1",
          0.0 <= minY and maxY <= 1.0 and msum < 1e-12)
    dx = 1.0 / n
    x3 = front_crossing(f, n, dx)
    check("rshock: final front found", x3 is not None)

    # ahead state untouched well beyond the front
    ahead = [i for i in range(n) if x3 is not None and (i + 0.5) * dx > x3 + 0.04]
    check("rshock: ahead state untouched (>=40 cells)", len(ahead) >= 40,
          f"{len(ahead)} cells")
    if ahead:
        T_initial = pR / (rhoR * R)
        check("rshock: ahead rho/p/T/u/Y exact",
              all(abs(f["rho"][i] - rhoR) <= 1e-10 * rhoR
                  and abs(f["p"][i] - pR) <= 1e-10 * pR
                  and abs(f["T"][i] - T_initial) <= 1e-9 * T_initial
                  and abs(f["U"][i][0]) <= 1e-10
                  and abs(f["Y_fuel"][i] - 0.2) <= 1e-10
                  and abs(f["Y_oxidiser"][i] - 0.8) <= 1e-10
                  and abs(f["Y_products"][i]) <= 1e-10 for i in ahead),
              f"T0 {T_initial:.9f}")
    # burnt plateau behind the front (away from the reaction layer)
    burnt = [i for i in range(n)
             if x3 is not None and 0.15 <= (i + 0.5) * dx <= x3 - 0.05]
    check("rshock: burnt plateau cells present", len(burnt) >= 100, str(len(burnt)))
    if burnt:
        minYp = min(f["Y_products"][i] for i in burnt)
        maxYf = max(f["Y_fuel"][i] for i in burnt)
        check("rshock: burnt plateau fully reacted",
              minYp > 0.99 and maxYf < 5e-3,
              f"min Yp {minYp:.4g} max Yf {maxYf:.4g}")

    # VTU-integrated total E + q m_fuel against the start invariant
    ev = 0.0
    for i in range(n):
        Y = [f["Y_fuel"][i], f["Y_oxidiser"][i], f["Y_products"][i]]
        cvG = sum(y * SP_FUEL.R / 0.4 for y in Y)
        ux, uy, uz = f["U"][i]
        ev += f["rho"][i] * (cvG * f["T"][i]
                             + 0.5 * (ux * ux + uy * uy + uz * uz)
                             + q * Y[0]) * V
    close("rshock: VTU E+q m_fuel matches start invariant", ev, inv0, 1e-8)

    # front speed over t = 2e-4 -> 3e-4 against the CJ speed
    src2 = re.sub(r"endTime\s+[0-9.eE+-]+;", "endTime 2.0e-4;", src)
    rc2, out2, d2 = run("rs_t2", src2)
    check("rshock: t=2e-4 run", rc2 == 0, out2[-200:])
    if rc2 == 0 and x3 is not None:
        p2 = os.path.join(d2, "caseReactionShock.vtu")
        if os.path.exists(p2):
            n2, f2 = read_vtu(p2)
            x2 = front_crossing(f2, n2, 1.0 / n2)
            check("rshock: t=2e-4 front found", x2 is not None)
            if x2 is not None:
                speed = (x3 - x2) / 1.0e-4
                cj = cj_detonation(rhoR, pR, gamma, R, q * 0.2)
                # sonic condition self-check of the CJ solver
                check("rshock: CJ solution sonic (w2 == c2)",
                      abs(cj["w"] - cj["a2"]) <= 1e-9 * cj["a2"])
                close("rshock: CJ speed value", cj["D"], 1818.910808, 1e-6)
                check("rshock: front speed within 2% of D_CJ",
                      abs(speed - cj["D"]) <= 0.02 * cj["D"],
                      f"speed {speed:.2f} D_CJ {cj['D']:.2f} "
                      f"({100.0 * (speed / cj['D'] - 1.0):+.2f}%)")
                print(f"  rshock: front speed {speed:.2f} m/s vs D_CJ "
                      f"{cj['D']:.2f} m/s ({100.0 * (speed / cj['D'] - 1.0):+.2f}%)")


# ===========================================================================
# 6. caseSlabRegion -- slab region in a resting uniform gas
# ===========================================================================
def check_slab_region():
    src = read_text(os.path.join(CASES, "caseSlabRegion.dict"))
    rc, out, d = run("slab", src)
    check("slab: runs", rc == 0, out[-300:])
    if rc != 0:
        return
    st = parse_start(out)
    rows = parse_euler_rows(out)
    mixes = parse_mix_rows(out)
    check("slab: start tail mixture species 2",
          st is not None and st["tail"] == "mixture species 2")
    check("slab: region echo",
          "compressible mixture region: plug slab x0 0.12 x1 0.27 rho 1"
          " p 100000 u 0" in out, "region line")
    check("slab: 4 frames", len(rows) == 4 and len(mixes) == 4,
          f"{len(rows)}/{len(mixes)}")

    R_air, R_he = SP_AIR.R, SP_HE.R
    T_air = 1.0e5 / (1.0 * R_air)
    T_he = 1.0e5 / (1.0 * R_he)
    V = (0.4 / 40.0) * 0.01 * 0.01
    inside = [i for i in range(40) if 0.12 <= (i + 0.5) * (0.4 / 40.0) < 0.27]
    check("slab: geometry counts 15 slab cells", len(inside) == 15,
          str(len(inside)))
    n_in = len(inside)
    want_he = n_in * V * 1.0
    want_air = (40 - n_in) * V * 1.0
    m0 = st["mass"]
    close("slab: start mass", m0, 40 * V, 1e-12)
    e0 = st["energy"]
    Tmean = (n_in * T_he + (40 - n_in) * T_air) / 40.0
    for k, (r, mx) in enumerate(zip(rows, mixes)):
        close(f"slab: frame {k} mass", r["mass"], m0, 1e-12)
        check(f"slab: frame {k} frozen momentum",
              abs(r["mom"]) <= 1e-18 and abs(r["impulse"]) <= 1e-18,
              f"{r['mom']} {r['impulse']}")
        close(f"slab: frame {k} frozen energy", r["energy"], e0, 1e-12)
        check(f"slab: frame {k} zero velocity pmin=pmax=1e5",
              r["pmin"] == 1.0e5 and r["pmax"] == 1.0e5,
              f"{r['pmin']}..{r['pmax']}")
        close(f"slab: frame {k} Tmin", mx["Tmin"], T_he, 1e-8)
        close(f"slab: frame {k} Tmax", mx["Tmax"], T_air, 1e-8)
        close(f"slab: frame {k} Tmean", mx["Tmean"], Tmean, 1e-8)
        check(f"slab: frame {k} Y extrema",
              mx["Ymin"] == 0.0 and mx["Ymax"] == 1.0)
        close(f"slab: frame {k} air mass", mx["mY"]["air"], want_air, 1e-12)
        close(f"slab: frame {k} helium mass", mx["mY"]["helium"], want_he, 1e-12)

    path = os.path.join(d, "caseSlabRegion.vtu")
    res = useful_fields_ok("slab", path, 40,
                           ["rho", "p", "U", "T", "c", "Y_air", "Y_helium"])
    if not res:
        return
    n, f = res
    maxT = maxc = maxgeom = 0.0
    for i in range(n):
        in_slab = 0.12 <= (i + 0.5) * (0.4 / 40.0) < 0.27
        want_he_i = 1.0 if in_slab else 0.0
        maxgeom = max(maxgeom, abs(f["Y_helium"][i] - want_he_i),
                      abs(f["Y_air"][i] - (1.0 - want_he_i)))
        Y = [f["Y_air"][i], f["Y_helium"][i]]
        RG = Y[0] * R_air + Y[1] * R_he
        cvG = Y[0] * R_air / 0.4 + Y[1] * R_he / 0.6667
        p_ind = f["rho"][i] * RG * f["T"][i]
        c_ind = math.sqrt((1.0 + RG / cvG) * p_ind / f["rho"][i])
        maxc = max(maxc, abs(c_ind - f["c"][i]) / f["c"][i],
                   abs(p_ind - f["p"][i]) / f["p"][i])
        T_want = T_he if in_slab else T_air
        maxT = max(maxT, abs(f["T"][i] - T_want) / T_want)
    check("slab: Y_helium is the exact geometric indicator", maxgeom <= 1e-12,
          f"{maxgeom:.3g}")
    check("slab: T matches pure-species values", maxT < 1e-8, f"{maxT:.3g}")
    check("slab: p/c closed-form closure", maxc < 1e-8, f"{maxc:.3g}")
    check("slab: all cells frozen rho/p/u",
          all(abs(f["p"][i] - 1.0e5) <= 1e-9 and abs(f["rho"][i] - 1.0) <= 1e-12
              and abs(f["U"][i][0]) <= 1e-12 for i in range(n)))
    # exact VTU-integrated species masses
    he_v = sum(f["rho"][i] * f["Y_helium"][i] * V for i in range(n))
    close("slab: VTU helium mass", he_v, want_he, 1e-12)


# ===========================================================================
# 7. caseBubble -- 2D circle initial region
# ===========================================================================
def check_bubble():
    src = read_text(os.path.join(CASES, "caseBubble.dict"))
    rc, out, d = run("bubble", src)
    check("bubble: runs", rc == 0, out[-300:])
    if rc != 0:
        return
    st = parse_start(out)
    rows = parse_euler_rows(out)
    mixes = parse_mix_rows(out)
    check("bubble: start tail mixture species 2",
          st is not None and st["tail"] == "mixture species 2")
    check("bubble: region echo",
          "compressible mixture region: bubble circle center (0.22 0.1 0)"
          " radius 0.04 rho 0.16046 p 100000 u 0" in out, "region line")
    check("bubble: 12 frames", len(rows) == 12 and len(mixes) == 12,
          f"{len(rows)}/{len(mixes)}")

    dx, dy, dz = 0.4 / 120.0, 0.2 / 60.0, 0.005
    V = dx * dy * dz
    n_in = 0
    m_air_want = 0.0
    m_he_want = 0.0
    for j in range(60):
        for i in range(120):
            x, y = (i + 0.5) * dx, (j + 0.5) * dy
            if math.hypot(x - 0.22, y - 0.1) <= 0.04:
                n_in += 1
                m_he_want += 0.16046 * V
            else:
                m_air_want += (3.4841 if x < 0.15 else 1.1614) * V
    m0 = st["mass"]
    check("bubble: start mass exact",
          abs(m0 - (m_air_want + m_he_want)) <= 1e-12 * m0,
          f"{m0:.12g} vs {m_air_want + m_he_want:.12g}")
    e0 = st["energy"]
    for k, (r, mx) in enumerate(zip(rows, mixes)):
        close(f"bubble: frame {k} mass", r["mass"], m0, 1e-12)
        check(f"bubble: frame {k} mom+impulse",
              abs(r["mom"] + r["impulse"]) <= 1e-9 * max(abs(r["impulse"]), 1e-12))
        close(f"bubble: frame {k} energy", r["energy"], e0, 1e-12)
        check(f"bubble: frame {k} p bounds",
              0.9999e5 <= r["pmin"] <= r["pmax"] <= 3.0e5 * 1.000001,
              f"{r['pmin']}..{r['pmax']}")
        check(f"bubble: frame {k} cfl<=1", r["cfl"] <= 1.0 + 1e-12)
        check(f"bubble: frame {k} Y bounds",
              0.0 <= mx["Ymin"] <= mx["Ymax"] <= 1.0)
        check(f"bubble: frame {k} species masses",
              abs(mx["mY"]["air"] - m_air_want) <= 1e-10 * m0
              and abs(mx["mY"]["helium"] - m_he_want) <= 1e-10 * m0
              and abs(mx["mY"]["air"] + mx["mY"]["helium"] - m0) <= 1e-10 * m0,
              f"{mx['mY']}")

    path = os.path.join(d, "caseBubble.vtu")
    res = useful_fields_ok("bubble", path, 7200,
                           ["rho", "p", "U", "T", "c", "Y_air", "Y_helium"])
    if not res:
        return
    n, f = res
    mp, mc, msum, minY, maxY = ideal_closure_errors(n, f, [SP_AIR, SP_HE])
    check("bubble: p re-derived from closed-form mixture (1e-8)", mp < 1e-8,
          f"{mp:.3g}")
    check("bubble: c re-derived from closed-form mixture (1e-8)", mc < 1e-8,
          f"{mc:.3g}")
    check("bubble: Y bounded and sum to 1",
          0.0 <= minY and maxY <= 1.0 and msum < 1e-9,
          f"{minY} {maxY} {msum:.3g}")
    print(f"  bubble closure: p {mp:.3g} c {mc:.3g} sumY {msum:.3g} geom n_in {n_in}")

    # geometry-weighted initial helium moments vs VTU final moments
    def init_moments():
        tot = cx = cy = 0.0
        for j in range(60):
            for i in range(120):
                x, y = (i + 0.5) * dx, (j + 0.5) * dy
                if math.hypot(x - 0.22, y - 0.1) <= 0.04:
                    w = 0.16046 * V
                    tot += w
                    cx += w * x
                    cy += w * y
        cx /= tot
        cy /= tot
        r2 = 0.0
        for j in range(60):
            for i in range(120):
                x, y = (i + 0.5) * dx, (j + 0.5) * dy
                if math.hypot(x - 0.22, y - 0.1) <= 0.04:
                    r2 += 0.16046 * V * ((x - cx) ** 2 + (y - cy) ** 2)
        return tot, cx, cy, math.sqrt(r2 / tot)
    tot0, cx0, cy0, rms0 = init_moments()
    tot = cx = cy = 0.0
    for i in range(n):
        w = f["rho"][i] * f["Y_helium"][i] * V
        x = (i % 120 + 0.5) * dx
        y = (i // 120 + 0.5) * dy
        tot += w
        cx += w * x
        cy += w * y
    cx /= tot
    cy /= tot
    r2 = 0.0
    for i in range(n):
        w = f["rho"][i] * f["Y_helium"][i] * V
        x = (i % 120 + 0.5) * dx
        y = (i // 120 + 0.5) * dy
        r2 += w * ((x - cx) ** 2 + (y - cy) ** 2)
    rms = math.sqrt(r2 / tot)
    close("bubble: helium mass conserved in VTU", tot, tot0, 1e-9)
    check("bubble: helium centroid shifted right", cx > cx0 + 0.02,
          f"cx {cx0:.4f} -> {cx:.4f}")
    check("bubble: helium centroid stays on axis", abs(cy - cy0) < 0.005,
          f"cy {cy0:.4f} -> {cy:.4f}")
    check("bubble: helium rms radius grew", rms > 1.02 * rms0,
          f"rms {rms0:.5f} -> {rms:.5f}")
    n_inter = sum(1 for v in f["Y_helium"] if 0.05 < v < 0.95)
    yhe_max = max(f["Y_helium"])
    check("bubble: Y_helium diluted (max < 0.9)", yhe_max < 0.9,
          f"max {yhe_max:.4g}")
    check("bubble: nontrivial mixed interface cells", n_inter > 100,
          f"{n_inter} cells")
    xs = [(i % 120 + 0.5) * dx for i in range(n) if f["Y_helium"][i] > 0.5]
    ys = [(i // 120 + 0.5) * dy for i in range(n) if f["Y_helium"][i] > 0.5]
    check("bubble: 2D deformation spans both axes",
          len(xs) > 10 and len(ys) > 10
          and max(xs) - min(xs) > 0.01 and max(ys) - min(ys) > 0.04,
          f"x span {max(xs) - min(xs):.4f} y span {max(ys) - min(ys):.4f}")
    # VTU-integrated total energy vs final report
    ev = 0.0
    for i in range(n):
        Y = [f["Y_air"][i], f["Y_helium"][i]]
        RG = Y[0] * SP_AIR.R + Y[1] * SP_HE.R
        cvG = Y[0] * SP_AIR.R / 0.4 + Y[1] * SP_HE.R / 0.6667
        ux, uy, uz = f["U"][i]
        ev += f["rho"][i] * (cvG * f["T"][i]
                             + 0.5 * (ux * ux + uy * uy + uz * uz)) * V
    close("bubble: VTU energy matches final report", ev, e0, 1e-8)
    print(f"  bubble moments: cx {cx0:.4f}->{cx:.4f} rms {rms0:.5f}->{rms:.5f} "
          f"mixed cells {n_inter}")


# ===========================================================================
# 8. caseLegacySod -- standing single-gas path without mixture{}
# ===========================================================================
def check_legacy_sod():
    src = read_text(os.path.join(CASES, "caseLegacySod.dict"))
    rc, out, d = run("legacy", src)
    check("legacy: runs", rc == 0, out[-300:])
    if rc != 0:
        return
    st = parse_start(out)
    rows = parse_euler_rows(out)
    check("legacy: start tail is gamma 1.4",
          st is not None and st["tail"] == "gamma 1.4",
          st["tail"] if st else "none")
    for word in ("mixture", "reaction"):
        check(f"legacy: no '{word}' log text",
              all(word not in s for s in log_lines(out)))
    check("legacy: 5 frames", len(rows) == 5, str(len(rows)))

    gamma = 1.4
    rhoL, pL = 1.0, 1.0
    rhoR, pR = 0.125, 0.1
    cL = math.sqrt(gamma * pL / rhoL)
    cR = math.sqrt(gamma * pR / rhoR)

    def flux(p, g, r, pk, ck):
        if p > pk:
            A = 2.0 / ((g + 1.0) * r)
            B = (g - 1.0) / (g + 1.0) * pk
            return (p - pk) * math.sqrt(A / (p + B))
        return 2.0 * ck / (g - 1.0) * ((p / pk) ** ((g - 1.0) / (2.0 * g)) - 1.0)
    lo, hi = 1e-6, 1e6
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if flux(mid, gamma, rhoL, pL, cL) + flux(mid, gamma, rhoR, pR, cR) > 0.0:
            hi = mid
        else:
            lo = mid
    pstar = 0.5 * (lo + hi)
    ustar = 0.5 * (flux(pstar, gamma, rhoR, pR, cR)
                   - flux(pstar, gamma, rhoL, pL, cL))
    rhoSL = rhoL * (pstar / pL) ** (1.0 / gamma)
    rhoSR = rhoR * ((pstar / pR + (gamma - 1.0) / (gamma + 1.0))
                    / ((gamma - 1.0) / (gamma + 1.0) * (pstar / pR) + 1.0))
    SR = cR * math.sqrt((gamma + 1.0) / (2.0 * gamma) * pstar / pR
                        + (gamma - 1.0) / (2.0 * gamma))
    t = 0.1
    xshock = 0.5 + SR * t
    xcontact = 0.5 + ustar * t
    check("legacy: exact Sod p*", abs(pstar - 0.30313) < 1e-3, f"{pstar:.6f}")
    check("legacy: exact Sod u*", abs(ustar - 0.92745) < 1e-3, f"{ustar:.6f}")

    m0 = st["mass"]
    e0 = st["energy"]
    for k, r in enumerate(rows):
        close(f"legacy: frame {k} mass", r["mass"], m0, 1e-12)
        check(f"legacy: frame {k} mom+impulse",
              abs(r["mom"] + r["impulse"]) <= 1e-9 * max(abs(r["impulse"]), 1e-12))
        close(f"legacy: frame {k} energy", r["energy"], e0, 1e-12)
        check(f"legacy: frame {k} p bounds",
              0.1 - 1e-9 <= r["pmin"] <= r["pmax"] <= 1.0 + 1e-9,
              f"{r['pmin']}..{r['pmax']}")
        check(f"legacy: frame {k} cfl<=1", r["cfl"] <= 1.0 + 1e-12)

    path = os.path.join(d, "caseLegacySod.vtu")
    res = useful_fields_ok("legacy", path, 80, ["rho", "p", "U"])
    if not res:
        return
    n, f = res
    for nm in ("T", "c"):
        check(f"legacy: no {nm} field", nm not in f)
    check("legacy: no Y_* field",
          not any(name.startswith("Y_") for name in f["_names"]),
          str(f["_names"]))
    dx = 1.0 / n
    # exact Sod 80-cell comparison: star plateau, contact and shock positions
    # region between contact and shock is [xcontact, xshock]; sample mid-star
    star = [i for i in range(n)
            if xcontact + 0.02 <= (i + 0.5) * dx <= xshock - 0.02]
    check("legacy: star plateau cells", len(star) >= 3, str(len(star)))
    if star:
        p_s = sum(f["p"][i] for i in star) / len(star)
        u_s = sum(f["U"][i][0] for i in star) / len(star)
        r_s = sum(f["rho"][i] for i in star) / len(star)
        check("legacy: star p within 3% of exact", abs(p_s - pstar) <= 0.03 * pstar,
              f"{p_s:.5f} vs {pstar:.5f}")
        check("legacy: star u within 3% of exact", abs(u_s - ustar) <= 0.03 * ustar,
              f"{u_s:.5f} vs {ustar:.5f}")
        check("legacy: star rho within 6% of exact rho*_R (first-order contact smearing)",
              abs(r_s - rhoSR) <= 0.06 * rhoSR,
              f"{r_s:.5f} vs {rhoSR:.5f}")
    check("legacy: far left untouched",
          f["rho"][0] == rhoL and f["p"][0] == pL and f["U"][0][0] == 0.0)
    check("legacy: far right untouched",
          f["rho"][-1] == rhoR and f["p"][-1] == pR and f["U"][-1][0] == 0.0)
    # shock position from density crossing at the midpoint of the jump
    xsh = None
    target = 0.5 * (rhoSR + rhoR)
    for i in range(n - 2, 0, -1):
        if f["rho"][i] > target >= f["rho"][i + 1]:
            frac = (f["rho"][i] - target) / (f["rho"][i] - f["rho"][i + 1])
            xsh = (i + 0.5 + frac) * dx
            break
    check("legacy: shock position within 2 cells of exact",
          xsh is not None and abs(xsh - xshock) <= 2.5 * dx,
          f"{xsh} vs {xshock:.4f}")
    xcon = None
    target_c = 0.5 * (rhoSL + rhoSR)
    for i in range(n - 2, 0, -1):
        if f["rho"][i] > target_c >= f["rho"][i + 1]:
            frac = (f["rho"][i] - target_c) / (f["rho"][i] - f["rho"][i + 1])
            xcon = (i + 0.5 + frac) * dx
            break
    check("legacy: contact position within 3 cells of exact",
          xcon is not None and abs(xcon - xcontact) <= 3.0 * dx,
          f"{xcon} vs {xcontact:.4f}")
    # integrate mass/energy from the VTU fields (no T/c: e = p/(gamma-1)/rho)
    V = dx * 0.01 * 0.01
    mv = sum(f["rho"][i] * V for i in range(n))
    close("legacy: VTU mass matches start", mv, m0, 1e-9)
    ev = 0.0
    for i in range(n):
        rho, p = f["rho"][i], f["p"][i]
        ux, uy, uz = f["U"][i]
        e = p / (gamma - 1.0) / rho
        ev += rho * (e + 0.5 * (ux * ux + uy * uy + uz * uz)) * V
    close("legacy: VTU energy matches final report", ev, e0, 1e-8)


# ===========================================================================
# 9. loud refusals
# ===========================================================================
def check_refusals():
    base = strip_comments(read_text(os.path.join(CASES, "case.dict")))
    ign = strip_comments(read_text(os.path.join(CASES, "caseIgnition.dict")))
    slab = strip_comments(read_text(os.path.join(CASES, "caseSlabRegion.dict")))
    bub = strip_comments(read_text(os.path.join(CASES, "caseBubble.dict")))
    pure = strip_comments(read_text(os.path.join(CASES, "casePrSpecies.dict")))

    # --- cross-gates with the single-gas / other arms -------------------
    refuse("mixture + eos", base + "\neos { type idealGas; }\n",
           "mixture{} declares its own per-species EOS")
    refuse("mixture + fluid", base + "\nfluid { gamma 1.4; }\n",
           "mixture{} replaces fluid{gamma}")
    refuse("mixture + viscous", base + "\nviscous { mu 1e-3; }\n",
           "mixture{} conflicts with viscous{}/heatFlux{}/transport{}")
    refuse("mixture + heatFlux", base + "\nheatFlux { kappa 2.5e-3; }\n",
           "mixture{} conflicts with viscous{}/heatFlux{}/transport{}")
    refuse("mixture + transport", base
           + "\ntransport { viscosity { model lbc; }"
           " conductivity { model eucken; } }\n",
           "transport{} requires eos{ type pengRobinsonMixture")
    refuse("mixture + implicit backwardEuler",
           base.replace("reportEvery 20;",
                        "reportEvery 20;\n    scheme backwardEuler;")
           + "\nimplicit { }\n",
           "mixture{} supports the explicit time arms")
    refuse("mixture + steady",
           re.sub(r"time\s*\{[^}]*\}", "steady { }\n\nimplicit { }", base),
           "mixture{} supports the explicit time arms")
    refuse("mixture + muscl",
           base + "\nreconstruction { scheme muscl; }\n",
           "mixture{} conflicts with reconstruction scheme muscl")
    refuse("mixture + characteristic",
           base + "\ncharacteristic { left { rho 1; p 1e5; velocity (0 0 0); } }\n",
           "characteristic boundaries carry the")

    # --- mixture{} / species{} / reaction{} declarations ----------------
    refuse("mixture unknown key",
           base.replace("mixture\n{", "mixture\n{\n    foo 1;", 1),
           "unknown key 'foo' in mixture{}")
    refuse("mixture missing species block",
           replace_block_body(base, "mixture", ""),
           "mixture{} must declare a species{} block")
    refuse("species not a block",
           base.replace("air    { type idealGas; gamma 1.4;    molarMass 0.0289644; }",
                        "air 1.0;"),
           "must be a block")
    refuse("species missing type",
           base.replace("air    { type idealGas; gamma 1.4;    molarMass 0.0289644; }",
                        "air    { gamma 1.4; molarMass 0.0289644; }"),
           "must declare 'type'")
    refuse("species unknown type",
           base.replace("type idealGas; gamma 1.4;",
                        "type vanDerWaals; gamma 1.4;"),
           "type 'vanDerWaals' is not implemented")
    refuse("ideal species unknown key",
           base.replace("gamma 1.4;    molarMass 0.0289644;",
                        "gamma 1.4; molarMass 0.0289644; Tc 1;"),
           "unknown key 'Tc'")
    refuse("ideal species missing gamma",
           base.replace("type idealGas; gamma 1.4;    molarMass 0.0289644;",
                        "type idealGas; molarMass 0.0289644;"),
           "must declare 'gamma'")
    refuse("ideal species missing molarMass",
           base.replace("type idealGas; gamma 1.4;    molarMass 0.0289644;",
                        "type idealGas; gamma 1.4;"),
           "must declare 'molarMass'")
    refuse("ideal species gamma <= 1",
           base.replace("gamma 1.4;", "gamma 0.9;"),
           "gamma must be finite and > 1")
    refuse("ideal species molarMass <= 0",
           base.replace("molarMass 0.0289644;", "molarMass -0.1;"),
           "molarMass must be finite and positive")
    refuse("reaction unknown key",
           ign.replace("fuel fuel;", "foo 1;\n        fuel fuel;"),
           "unknown key 'foo' in reaction{}")
    refuse("reaction missing Ea",
           ign.replace("Ea 2.0e4;", ""),
           "reaction{} must declare 'Ea'")
    refuse("reaction fuel undeclared species",
           ign.replace("fuel fuel;", "fuel methane;"),
           "reaction{} fuel 'methane' is not a declared mixture species")
    refuse("reaction species not distinct",
           ign.replace("product products;", "product fuel;"),
           "fuel, oxidiser and product must be three distinct species")
    refuse("reaction A non-positive",
           ign.replace("A 2.0e5;", "A 0.0;"),
           "reaction A must be finite and positive")
    refuse("reaction Ea negative",
           ign.replace("Ea 2.0e4;", "Ea -1.0;"),
           "reaction Ea must be finite and non-negative")
    refuse("reaction s non-positive",
           ign.replace("s 4.0;", "s 0.0;"),
           "reaction s must be finite and positive")
    refuse("reaction q non-positive",
           ign.replace("q 8.0e6;", "q -1.0;"),
           "reaction q must be finite and positive")
    # pure PR species cpA below the gas constant
    refuse("PR species cpA/M below R",
           replace_block_body(base, "mixture",
                              "    species { carbonDioxide { type pengRobinson;"
                              " Tc 304.128; Pc 7.3773e6; omega 0.2239;"
                              " M 0.044010; cpA 2.0; cpB 0.0; } }")
           .replace("Y { air 1.0; helium 0.0; }", "Y { carbonDioxide 1.0; }")
           .replace("Y { air 0.0; helium 1.0; }", "Y { carbonDioxide 1.0; }"),
           "cpA/M must exceed its gas constant")

    # --- initial Y{} and regions ---------------------------------------
    refuse("Y missing on a side",
           base.replace("left  { rho 3.4841;  u 0; p 3.0e5; Y { air 1.0; helium 0.0; } }",
                        "left  { rho 3.4841;  u 0; p 3.0e5; }"),
           "initial left: mixture{} needs a Y{...} block")
    refuse("Y unknown species",
           base.replace("Y { air 1.0; helium 0.0; }",
                        "Y { argon 1.0; helium 0.0; }"),
           "Y{} names unknown species 'argon'")
    refuse("Y missing species",
           base.replace("Y { air 1.0; helium 0.0; }", "Y { air 1.0; }"),
           "Y{} must declare every species (missing 'helium')")
    refuse("Y negative fraction",
           slab.replace("Y { air 0.0; helium 1.0; }",
                        "Y { air 0.0; helium -0.1; }"),
           "mass fraction for 'helium' must be finite and non-negative")
    refuse("Y sum not 1",
           base.replace("Y { air 1.0; helium 0.0; }",
                        "Y { air 0.9; helium 0.0; }"),
           "Y{} mass fractions must sum to 1")
    refuse("region unknown type",
           slab.replace("type slab;", "type disk;"),
           "type 'disk' is not implemented")
    refuse("region unknown key",
           slab.replace("x1 0.27;", "x1 0.27; radius 0.1;"),
           "unknown key 'radius' in slab region")
    refuse("circle region missing radius",
           bub.replace("radius 0.04;", ""),
           "must declare 'radius'")
    refuse("circle region radius non-positive",
           bub.replace("radius 0.04;", "radius -0.1;"),
           "radius must be finite and positive")
    refuse("slab region x1 <= x0",
           slab.replace("x1 0.27;", "x1 0.10;"),
           "needs finite x0 < x1")
    refuse("region rho non-positive",
           slab.replace("rho 1.0; p 1.0e5; u 0; Y", "rho 0.0; p 1.0e5; u 0; Y"),
           "rho must be finite and positive")
    refuse("region p non-positive",
           slab.replace("rho 1.0; p 1.0e5; u 0; Y", "rho 1.0; p -1.0e5; u 0; Y"),
           "p must be finite and positive")
    refuse("regions overlap",
           bub.replace("bubble\n        {\n",
                       "bubble2 { type circle; center (0.22 0.1 0);"
                       " radius 0.02; rho 1.0; p 1.0e5; u 0;"
                       " Y { air 1.0; helium 0.0; } }\n"
                       "        bubble\n        {\n"),
           "overlap in cell")


# ===========================================================================
# run
# ===========================================================================
check_case_double_gas()
check_pr_twin()
check_mixed_hem()
check_ignition()
check_reaction_shock()
check_slab_region()
check_bubble()
check_legacy_sod()
check_refusals()

if FAILS:
    print(f"FAIL ({len(FAILS)} of {NCHECKS} checks)")
    for f in FAILS:
        print(" -", f)
    sys.exit(1)
print(f"PASS: compressible composition mixture + one-step reaction "
      f"({NCHECKS} checks)")
