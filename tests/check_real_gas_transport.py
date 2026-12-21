#!/usr/bin/env python3
"""5.554 (REALTRANS): multi-component Peng-Robinson real gas with declared kij
and Mathias-Copeman / Twu alpha arms, temperature/pressure-dependent
transport (LBC viscosity + Eucken conductivity), and the pvt::phFlash probe.

Verifies tests/cases/realGasTransport/case.dict:

1. Independent mixture arithmetic. The checker restates the declared mixture
   (methane 0.7 / carbonDioxide 0.3, kij 0.0919, Twu alpha on methane,
   Mathias-Copeman alpha on carbonDioxide, declared cpA/cpB) with its own PR
   constants, its own closed-form alpha derivatives (cross-checked against
   central finite differences of alpha itself, and of a_mix(T), so the second
   derivative cannot be a shared algebra slip), its own energy inversion and
   sound-speed closure. Every VTU cell's T and c are re-derived from the
   written (rho, p) and compared to 1e-8.
2. Transport closures. Each cell's mu (LBC at the EOS molar volume, pvt
   PR76 Zc = 0.3074 critical-volume fallback) and kappa (Eucken on the
   mass-basis cp) are re-derived from the same (rho, p) and compared to the
   written mu/kappa fields to 1e-9; the fields are non-constant across the
   wave, proving they are evaluated per cell and not frozen.
3. Conservation and dissipation. Mass is exact to 1e-12, momentum balances the
   wall impulse, energy is monotone non-increasing with a strictly positive
   viscous/conductive drop, and the VTU-integrated mass/energy re-derives the
   report totals.
4. Gated twin. Removing transport{} and thermoProbe{} leaves the mixture EOS
   march with no mu/kappa fields and no transport/probe log lines, energy
   exactly conserved (inviscid), and its final energy strictly above the
   transported run's.
5. Alpha arms end to end. Pure CO2 decks with Mathias-Copeman and Twu alpha
   declarations (left state above Tc, right state below Tc, so both MC
   branches are exercised) re-derive T/c against the same independent PR
   closure with that alpha, and differ from the undeclared-kappa twin --
   proving the declared arm is consumed. The undeclared-kappa arithmetic is
   guarded by verify.realGasShockTube / verify.compressibleImplicit separately.
6. phFlash route. The logged (p, h) probe temperature must satisfy the
   checker's own single-phase vapour mixture enthalpy H(T, p) = hTarget to
   1e-5 J/mol, agree with its own bisection of H to 1e-4 K, stay inside the
   declared bracket and be single-phase vapour.
7. Loud refusals (mixture, kij, cp, alpha, transport, thermoProbe declarations,
   phFlash bracket).
"""
import math
import os
import re
import subprocess
import sys
import tempfile

if len(sys.argv) != 3:
    raise SystemExit("usage: check_real_gas_transport.py <exe> <case.dict>")

exe, case = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2])

RGAS = 8.314462618
OMEGA_A = 0.45723552892138218   # PR (1976) omega_a (pvt single source)
OMEGA_B = 0.07779607390388846   # PR (1976) omega_b
PURE_OMEGA_A = 0.45724          # pure PengRobinsonEos historical constants
PURE_OMEGA_B = 0.07780
KATM = 101325.0
ZC_LBC = 0.3074                 # PR76 universal Zc (LBC critical-volume fallback)

# Built-in pvt component table (src/pvt/src/components.cpp), restated here
# with the published critical constants: M [kg/mol], Tc [K], Pc [Pa], omega.
COMPONENTS = {
    "methane":       dict(M=16.043e-3, Tc=190.564, Pc=4.5992e6, omega=0.0115),
    "carbonDioxide": dict(M=44.010e-3, Tc=304.128, Pc=7.3773e6, omega=0.2239),
}

# Declarations of tests/cases/realGasTransport/case.dict restated for the
# independent arithmetic (a case edit that desynchronises them fails the
# VTU / log comparisons below).
MAIN_NAMES = ["methane", "carbonDioxide"]
MAIN_Z = [0.7, 0.3]
MAIN_KIJ = {(0, 1): 0.0919}
MAIN_CP_A = {"methane": 35.69, "carbonDioxide": 22.26}
MAIN_CP_B = {"methane": 0.0120, "carbonDioxide": 0.0598}
MAIN_ALPHA = {
    "methane": ("twu", (0.25, 0.35, 0.12)),
    "carbonDioxide": ("mc", (0.45, 0.12, 0.07)),
}
PROBE = dict(p=2.0e5, h=4145.0, Tmin=250.0, Tmax=600.0, referenceT=298.15)

PURE_CO2 = dict(Tc=304.128, Pc=7.3773e6, omega=0.2239, M=44.010e-3,
                cpA=22.26, cpB=5.981e-2)


def alpha_derivs(T, Tc, omega, spec):
    """alpha(T), dalpha/dT and d2alpha/dT2 for one component.

    spec = ('pr', ()) | ('mc', (c1,c2,c3)) | ('twu', (L,M,K)).
    Independent closed forms of the published alpha functions:
      PR76/78 : alpha = [1 + kappa (1 - sqrt(Tr))]^2
      MC (83) : Tr<=1 alpha = [1 + c1 u + c2 u^2 + c3 u^3]^2, u = 1 - sqrt(Tr)
                Tr> 1 alpha = 1 (published extrapolation arm)
      Twu (95): alpha = exp[(1-Tr)(L + M(1+Tr) + K(1+Tr+Tr^2))]
    """
    model, co = spec
    Tr = T / Tc
    s = math.sqrt(Tr)
    if model == "twu":
        L, M, K = co
        F = (1.0 - Tr) * (L + M * (1.0 + Tr) + K * (1.0 + Tr + Tr * Tr))
        a = math.exp(F)
        Fp = -(L + 2.0 * M * Tr + 3.0 * K * Tr * Tr) / Tc
        Fpp = -(2.0 * M + 6.0 * K * Tr) / (Tc * Tc)
        return a, a * Fp, a * (Fpp + Fp * Fp)
    if model == "mc":
        if s > 1.0:
            return 1.0, 0.0, 0.0
        c1, c2, c3 = co
        u = 1.0 - s
        f = 1.0 + u * (c1 + u * (c2 + u * c3))
        g = c1 + u * (2.0 * c2 + 3.0 * u * c3)
        h = 2.0 * c2 + 6.0 * c3 * u
        rootTTc = math.sqrt(T * Tc)
        du = -1.0 / (2.0 * rootTTc)
        d2u = 1.0 / (4.0 * T * rootTTc)
        return f * f, 2.0 * f * g * du, 2.0 * (g * g * du * du
                                                + f * (h * du * du + g * d2u))
    # PR76/PR78 kappa branch
    if omega <= 0.491:
        k = 0.37464 + 1.54226 * omega - 0.26992 * omega * omega
    else:
        k = (0.379642 + 1.48503 * omega - 0.164423 * omega * omega
             + 0.016666 * omega ** 3)
    f = 1.0 + k * (1.0 - s)
    rootTTc = math.sqrt(T * Tc)
    d1 = -k * f / rootTTc
    d2 = k * k / (2.0 * T * Tc) + k * f / (2.0 * T * rootTTc)
    return f * f, d1, d2


class PrFluid:
    """PR cubic with van der Waals one-fluid mixing for a fixed composition.

    Generalised over the two PR constant sets the repo prices: the mixture
    closure mirrors pvt::mixtureParameters (OMEGA_A / OMEGA_B) while the pure
    PengRobinsonEos keeps its historical rounded constants. The gas branch
    inverts (rho, p) -> T by Newton on p(T) and closes c^2 = (cp/cv) dp/drho.
    """

    def __init__(self, names, z, cpA, cpB, alpha, kij=None,
                 omega_a=OMEGA_A, omega_b=OMEGA_B):
        self.comps = [COMPONENTS[n] for n in names]
        self.z = z
        self.cpA = [cpA[n] for n in names]
        self.cpB = [cpB[n] for n in names]
        self.alpha = [alpha[n] for n in names]
        self.kij = kij or {}
        self.omega_a = omega_a
        self.omega_b = omega_b
        self.M = sum(zi * c["M"] for zi, c in zip(z, self.comps))
        self.cpAm = sum(zi * a for zi, a in zip(z, self.cpA))
        self.cpBm = sum(zi * b for zi, b in zip(z, self.cpB))
        self.b = sum(zi * omega_b * RGAS * c["Tc"] / c["Pc"]
                     for zi, c in zip(z, self.comps))

    def a_terms(self, T):
        a, da, d2a = [], [], []
        for c, spec in zip(self.comps, self.alpha):
            al, dal, d2al = alpha_derivs(T, c["Tc"], c["omega"], spec)
            aC = self.omega_a * (RGAS * c["Tc"]) ** 2 / c["Pc"]
            a.append(aC * al)
            da.append(aC * dal)
            d2a.append(aC * d2al)
        return a, da, d2a

    def a_mix_derivs(self, T):
        a, da, d2a = self.a_terms(T)
        n = len(a)
        am = dam = d2am = 0.0
        for i in range(n):
            for j in range(n):
                k = self.kij.get((min(i, j), max(i, j)), 0.0)
                s = math.sqrt(a[i] * a[j])
                li, lj = da[i] / a[i], da[j] / a[j]
                sp = 0.5 * s * (li + lj)
                lpi = d2a[i] / a[i] - li * li
                lpj = d2a[j] / a[j] - lj * lj
                spp = s * (0.5 * (lpi + lpj) + 0.25 * (li + lj) ** 2)
                xx = self.z[i] * self.z[j]
                am += xx * s * (1.0 - k)
                dam += xx * sp * (1.0 - k)
                d2am += xx * spp * (1.0 - k)
        return am, dam, d2am

    def p(self, T, rho):
        v = self.M / rho
        am, _, _ = self.a_mix_derivs(T)
        den = v * v + 2.0 * self.b * v - self.b * self.b
        return RGAS * T / (v - self.b) - am / den

    def T_from_p(self, rho, p):
        v = self.M / rho
        if not v > self.b:
            raise ValueError("v <= b")
        T = p * v / RGAS
        for _ in range(100):
            am, dam, _ = self.a_mix_derivs(T)
            den = v * v + 2.0 * self.b * v - self.b * self.b
            f = RGAS * T / (v - self.b) - am / den - p
            df = RGAS / (v - self.b) - dam / den
            if abs(f) <= 1e-13 * max(abs(p), 1.0):
                break
            T -= f / df
        return T

    def e_mass(self, T, rho):
        v = self.M / rho
        am, dam, _ = self.a_mix_derivs(T)
        sq2 = math.sqrt(2.0)
        L = math.log((v + (1.0 + sq2) * self.b) / (v + (1.0 - sq2) * self.b))
        u_dep = (T * dam - am) * L / (2.0 * sq2 * self.b)
        return (self.cpAm * T + 0.5 * self.cpBm * T * T - RGAS * T
                + u_dep) / self.M

    def cv_molar(self, T, rho):
        v = self.M / rho
        am, dam, d2am = self.a_mix_derivs(T)
        sq2 = math.sqrt(2.0)
        L = math.log((v + (1.0 + sq2) * self.b) / (v + (1.0 - sq2) * self.b))
        return self.cpAm + self.cpBm * T - RGAS + T * d2am * L / (2.0 * sq2 * self.b)

    def c_and_cp(self, rho, p):
        T = self.T_from_p(rho, p)
        v = self.M / rho
        am, dam, _ = self.a_mix_derivs(T)
        den = v * v + 2.0 * self.b * v - self.b * self.b
        dpdT = RGAS / (v - self.b) - dam / den
        dpdv = (-RGAS * T / (v - self.b) ** 2
                + am * (2.0 * v + 2.0 * self.b) / den ** 2)
        cv = self.cv_molar(T, rho)
        cp = cv - T * dpdT * dpdT / dpdv
        c = math.sqrt((cp / cv) * (-(v * v / self.M) * dpdv))
        return c, cp

    def vapour_volume(self, T, p):
        v = RGAS * T / p
        am, _, _ = self.a_mix_derivs(T)
        b = self.b
        for _ in range(100):
            den = v * v + 2.0 * b * v - b * b
            f = RGAS * T / (v - b) - am / den - p
            df = -RGAS * T / (v - b) ** 2 + am * (2.0 * v + 2.0 * b) / den ** 2
            if abs(f) <= 1e-12 * max(p, 1.0):
                break
            v -= f / df
        return v

    def h_vapour_molar(self, T, p, Tref):
        """Molar vapour enthalpy: ideal-gas rise from Tref + PR departure."""
        v = self.vapour_volume(T, p)
        Z = p * v / (RGAS * T)
        B = self.b * p / (RGAS * T)
        am, dam, _ = self.a_mix_derivs(T)
        sq2 = math.sqrt(2.0)
        logt = math.log((Z + (1.0 + sq2) * B) / (Z + (1.0 - sq2) * B))
        hR = RGAS * T * (Z - 1.0) + (T * dam - am) / (2.0 * sq2 * self.b) * logt
        hig = sum(zi * (self.cpA[i] * (T - Tref)
                        + 0.5 * self.cpB[i] * (T * T - Tref * Tref))
                  for i, zi in enumerate(self.z))
        return hig + hR


def stiel_thodos_viscosity(T, Tc, Pc, mw_g):
    """Stiel-Thodos dilute-gas viscosity [Pa s]; MW [g/mol]."""
    xi = Tc ** (1.0 / 6.0) / (math.sqrt(mw_g) * (Pc / KATM) ** (2.0 / 3.0))
    Tr = T / Tc
    if Tr > 1.5:
        mu_cp = 17.78e-5 * (4.58 * Tr - 1.67) ** 0.625 / xi
    else:
        mu_cp = 34.0e-5 * Tr ** 0.94 / xi
    return mu_cp * 1.0e-3


def lbc_viscosity(T, Vm, zs, comps):
    """Lohrenz-Bray-Clark residual viscosity [Pa s] with PR76 Zc fallback."""
    Tc = sum(z * c["Tc"] for z, c in zip(zs, comps))
    Pc = sum(z * c["Pc"] for z, c in zip(zs, comps))
    mw = [c["M"] * 1.0e3 for c in comps]
    mw_g = sum(z * m for z, m in zip(zs, mw))
    Vc = sum(z * ZC_LBC * RGAS * c["Tc"] / c["Pc"] for z, c in zip(zs, comps))
    rr = Vc / Vm
    num = sum(z * stiel_thodos_viscosity(T, c["Tc"], c["Pc"], m) * math.sqrt(m)
              for z, c, m in zip(zs, comps, mw))
    den = sum(z * math.sqrt(m) for z, m in zip(zs, mw))
    mu0_cp = num / den * 1.0e3                       # Pa s -> cP
    xi = Tc ** (1.0 / 6.0) / (math.sqrt(mw_g) * (Pc / KATM) ** (2.0 / 3.0))
    poly = (0.1023 + 0.023364 * rr + 0.058533 * rr ** 2
            - 0.040758 * rr ** 3 + 0.0093324 * rr ** 4)
    mu_cp = mu0_cp + (poly ** 4 - 1.0e-4) / xi
    return mu_cp * 1.0e-3


def eucken_kappa(mu, cp_mass, molar_mass):
    return mu * (cp_mass + 1.25 * RGAS / molar_mass)


def run(path, cwd):
    return subprocess.run([exe, path], capture_output=True, text=True, cwd=cwd)


def strip_comments(text):
    return "\n".join(l.split("//")[0] for l in text.splitlines())


def find_block(text, key):
    """Locate `key { ... }` with brace matching; returns (start_brace, end_after_close)."""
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
                return s, end
        i += 1
    raise SystemExit(f"unbalanced block {key}")


def strip_block(text, key):
    loc = find_block(text, key)
    if not loc:
        return text
    m = re.search(r"\b" + key + r"\s*\{", text)
    return text[:m.start()] + text[loc[1]:]


def replace_block_body(text, key, body):
    loc = find_block(text, key)
    if not loc:
        raise SystemExit(f"missing block {key}")
    return text[:loc[0]] + "{\n" + body + "\n}" + text[loc[1]:]


def read_vtu(path):
    txt = open(path).read()
    out = {}
    ncell = int(re.search(r'<Piece\b[^>]*\bNumberOfCells="(\d+)"', txt).group(1))
    for m in re.finditer(r"<DataArray\b([^>]*)>(.*?)</DataArray>", txt, re.S):
        attrs, body = m.group(1), m.group(2)
        nm = re.search(r'\bName="([^"]+)"', attrs)
        if not nm or 'type="Float64"' not in attrs:
            continue
        name = nm.group(1)
        vals = [float(x) for x in body.split()]
        if name in ("rho", "p", "T", "c", "mu", "kappa"):
            out[name] = vals
        elif name == "U":
            out["U"] = [tuple(vals[3 * i:3 * i + 3]) for i in range(ncell)]
    return ncell, out


fails = []
n_checks = 0


def check(name, ok, detail=""):
    global n_checks
    n_checks += 1
    if not ok:
        fails.append(f"{name} {detail}".strip())


def close(name, got, want, rtol, atol=0.0):
    ok = abs(got - want) <= atol + rtol * abs(want)
    check(name, ok, f"got {got:.12g} want {want:.12g}")


def pure_alpha_case(alpha_line):
    return f"""
eos
{{
    type pengRobinson;
    Tc 304.128;
    Pc 7.3773e6;
    omega 0.2239;
    M 0.044010;
    cpA 22.26;
    cpB 5.981e-2;
{alpha_line}
}}

block
{{
    min (0 0 0);
    max (1 0.01 0.01);
    cells (40 1 1);
}}

initial
{{
    diaphragm 0.5;
    left  {{ rho 2.0; u 0; p 2.0e5; }}
    right {{ rho 2.2; u 0; p 1.0e5; }}
}}

time
{{
    dt 1.0e-5;
    endTime 8.0e-5;
    reportEvery 4;
}}

output
{{
    vtk alphaFinal.vtu;
}}
"""


with tempfile.TemporaryDirectory(prefix="cf_rt_") as td:
    src = open(case).read()
    clean = strip_comments(src)
    dt = float(re.search(r"\bdt\s+([-+0-9.eE]+)\s*;", clean).group(1))
    end_time = float(re.search(r"\bendTime\s+([-+0-9.eE]+)\s*;", clean).group(1))
    report_every = int(float(re.search(r"\breportEvery\s+([-+0-9.eE]+)\s*;", clean).group(1)))
    n_steps = round(end_time / dt)

    # ---------------------------------------------------------- independent math
    mix = PrFluid(MAIN_NAMES, MAIN_Z, MAIN_CP_A, MAIN_CP_B, MAIN_ALPHA, MAIN_KIJ)

    # --- alpha second-derivative cross-check against finite differences of
    # alpha itself (all arms, both MC branches away from Tc) ---
    max_a1 = max_a2 = 0.0
    for cname, spec in MAIN_ALPHA.items():
        comp = COMPONENTS[cname]
        for T in (255.0, 280.0, 400.0, 520.0):
            if abs(T - comp["Tc"]) < 5.0:
                continue
            a, d1, d2 = alpha_derivs(T, comp["Tc"], comp["omega"], spec)
            h = 1e-3 * T
            ap, _, _ = alpha_derivs(T + h, comp["Tc"], comp["omega"], spec)
            am, _, _ = alpha_derivs(T - h, comp["Tc"], comp["omega"], spec)
            f1 = (ap - am) / (2.0 * h)
            f2 = (ap - 2.0 * a + am) / (h * h)
            max_a1 = max(max_a1, abs(d1 - f1) / max(abs(d1), 1e-14))
            max_a2 = max(max_a2, abs(d2 - f2) / max(abs(d2), 1e-14))
    check("alpha derivatives match finite differences", max_a1 < 2e-4 and max_a2 < 2e-3,
          f"first {max_a1:.3g} second {max_a2:.3g}")

    # --- a_mix(T) first/second derivative cross-check ---
    max_m1 = max_m2 = 0.0
    for T in (270.0, 295.0, 350.0):
        am, dam, d2am = mix.a_mix_derivs(T)
        h = 1e-3 * T
        ap = mix.a_mix_derivs(T + h)[0]
        aa = mix.a_mix_derivs(T - h)[0]
        f1 = (ap - aa) / (2.0 * h)
        f2 = (ap - 2.0 * am + aa) / (h * h)
        max_m1 = max(max_m1, abs(dam - f1) / abs(dam))
        max_m2 = max(max_m2, abs(d2am - f2) / abs(d2am))
    check("mixture a_mix derivatives match finite differences",
          max_m1 < 2e-4 and max_m2 < 2e-3,
          f"first {max_m1:.3g} second {max_m2:.3g}")

    # ------------------------------------------------------------- main run
    work = os.path.join(td, "main")
    os.makedirs(work)
    open(os.path.join(work, "case.dict"), "w").write(src)
    out = run("case.dict", work)
    check("main case runs", out.returncode == 0, out.stderr[:300])
    stdout = out.stdout

    start = re.search(
        r"euler start: cells (\d+) mass ([-+0-9.eE]+) mom ([-+0-9.eE]+) "
        r"energy ([-+0-9.eE]+) dt ([-+0-9.eE]+) endTime ([-+0-9.eE]+) "
        r"eos pengRobinsonMixture", stdout)
    check("start line declares pengRobinsonMixture", start is not None)
    eos_line = re.search(
        r"compressible eos: pengRobinsonMixture components (\d+) molarMass "
        r"([-+0-9.eE]+) bMix ([-+0-9.eE]+) cpA ([-+0-9.eE]+) cpB ([-+0-9.eE]+)",
        stdout)
    check("mixture eos report line present", eos_line is not None)
    if eos_line:
        check("mixture component count", int(eos_line.group(1)) == 2)
        close("mixture molarMass", float(eos_line.group(2)), mix.M, 1e-9)
        close("mixture bMix", float(eos_line.group(3)), mix.b, 1e-9)
        close("mixture cpA", float(eos_line.group(4)), mix.cpAm, 1e-9)
        close("mixture cpB", float(eos_line.group(5)), mix.cpBm, 1e-9)
    check("transport report line",
          "compressible transport: viscosity lbc conductivity eucken" in stdout)

    # --- phFlash probe: independent single-phase vapour enthalpy ---
    probe = re.search(
        r"compressible thermoProbe: phFlash T ([-+0-9.eE]+) p ([-+0-9.eE]+) "
        r"hTarget ([-+0-9.eE]+) enthalpy ([-+0-9.eE]+) residual ([-+0-9.eE]+) "
        r"iterations (\d+) vaporFraction ([-+0-9.eE]+) singlePhase (\w+)", stdout)
    check("thermoProbe phFlash line present", probe is not None)
    if probe:
        Tp = float(probe.group(1))
        pp = float(probe.group(2))
        hT = float(probe.group(3))
        hsol = float(probe.group(4))
        res = float(probe.group(5))
        iters = int(probe.group(6))
        vf = float(probe.group(7))
        single = probe.group(8)
        close("probe p echoes declaration", pp, PROBE["p"], 1e-12)
        close("probe hTarget echoes declaration", hT, PROBE["h"], 1e-12)
        check("probe converged residual", res < 1.0e-6, f"res {res:.3g}")
        check("probe iterations within cap", 1 <= iters <= 200, f"it {iters}")
        check("probe stays inside bracket",
              PROBE["Tmin"] + 1.0 < Tp < PROBE["Tmax"] - 1.0, f"T {Tp}")
        check("probe single-phase vapour", single == "true" and abs(vf - 1.0) < 1e-12,
              f"single {single} beta {vf}")
        h_ind = mix.h_vapour_molar(Tp, pp, PROBE["referenceT"])
        check("probe H(T_logged,p) == hTarget (independent)",
              abs(h_ind - PROBE["h"]) < 1.0e-5,
              f"H {h_ind:.9f} target {PROBE['h']:.9f}")
        close("probe logged enthalpy matches independent", hsol, h_ind, 0.0, 1e-5)
        # independent bisection of H(T, p) = hTarget
        lo, hi = PROBE["Tmin"], PROBE["Tmax"]
        for _ in range(120):
            mid = 0.5 * (lo + hi)
            if mix.h_vapour_molar(mid, pp, PROBE["referenceT"]) < PROBE["h"]:
                lo = mid
            else:
                hi = mid
        Tstar = 0.5 * (lo + hi)
        check("probe T matches independent bisection",
              abs(Tp - Tstar) < 1.0e-4, f"T {Tp:.8f} T* {Tstar:.8f}")

    # --- conservation rows ---
    rows = re.findall(
        r"euler t ([-+0-9.eE]+) mass ([-+0-9.eE]+) mom ([-+0-9.eE]+) "
        r"energy ([-+0-9.eE]+) impulse ([-+0-9.eE]+) pmin ([-+0-9.eE]+) "
        r"pmax ([-+0-9.eE]+) cfl ([-+0-9.eE]+)", stdout)
    check("report rows count", len(rows) == n_steps // report_every,
          f"got {len(rows)} want {n_steps // report_every}")
    mass0 = float(start.group(2)) if start else 0.0
    energy0 = float(start.group(4)) if start else 0.0
    energies = []
    for t, mass, mom, energy, impulse, pmin, pmax, cfl in rows:
        close(f"mass conserved t={t}", float(mass), mass0, 1e-12)
        check(f"mom+impulse=0 t={t}",
              abs(float(mom) + float(impulse)) <= 1e-9 * max(1.0, abs(float(impulse))))
        check(f"p positive t={t}", float(pmin) > 0.0)
        check(f"p bounded t={t}", float(pmax) <= 4.0e5 * (1.0 + 1e-9))
        check(f"CFL<=1 t={t}", float(cfl) <= 1.0 + 1e-12)
        energies.append(float(energy))
    check("energy monotone non-increasing",
          all(energies[i + 1] <= energies[i] * (1.0 + 1e-12)
              for i in range(len(energies) - 1)), str(energies))
    drop = energies[0] - energies[-1] if energies else 0.0
    check("dissipative energy drop observable", drop > 1e-12 * energy0,
          f"drop {drop:.3e}")

    # --- VTU per-cell closure verification ---
    vtu_path = os.path.join(work, "realGasTransport.vtu")
    check("main VTU written", os.path.exists(vtu_path))
    if os.path.exists(vtu_path):
        n, f = read_vtu(vtu_path)
        check("VTU cell count", n == 60, f"got {n}")
        for key in ("rho", "p", "U", "T", "c", "mu", "kappa"):
            check(f"VTU has {key}", key in f)
        if all(k in f for k in ("rho", "p", "T", "c", "mu", "kappa", "U")):
            maxT = maxC = maxMu = maxK = 0.0
            for i in range(n):
                rho, p = f["rho"][i], f["p"][i]
                T_v, c_v = f["T"][i], f["c"][i]
                mu_v, k_v = f["mu"][i], f["kappa"][i]
                check(f"cell {i} positive rho/p/T/c/mu/kappa",
                      rho > 0 and p > 0 and T_v > 0 and c_v > 0 and mu_v > 0 and k_v > 0)
                T_i = mix.T_from_p(rho, p)
                c_i, cp_i = mix.c_and_cp(rho, p)
                mu_i = lbc_viscosity(T_i, mix.M / rho, MAIN_Z, mix.comps)
                k_i = eucken_kappa(mu_i, cp_i / mix.M, mix.M)
                maxT = max(maxT, abs(T_v - T_i) / T_i)
                maxC = max(maxC, abs(c_v - c_i) / c_i)
                maxMu = max(maxMu, abs(mu_v - mu_i) / mu_i)
                maxK = max(maxK, abs(k_v - k_i) / k_i)
            check("VTU T re-derived from mixture EOS (1e-8)", maxT < 1e-8, f"{maxT:.3g}")
            check("VTU c re-derived from mixture EOS (1e-8)", maxC < 1e-8, f"{maxC:.3g}")
            check("VTU mu re-derived from LBC (1e-9)", maxMu < 1e-9, f"{maxMu:.3g}")
            check("VTU kappa re-derived from Eucken (1e-9)", maxK < 1e-9, f"{maxK:.3g}")
            print(f"  VTU max rel err: T {maxT:.3g} c {maxC:.3g} "
                  f"mu {maxMu:.3g} kappa {maxK:.3g}")
            # transport fields must vary across the wave (per-cell closure)
            check("mu field is cell-dependent",
                  max(f["mu"]) > min(f["mu"]) * (1.0 + 1e-3))
            check("kappa field is cell-dependent",
                  max(f["kappa"]) > min(f["kappa"]) * (1.0 + 1e-3))
            # VTU-integrated mass and energy against the report totals
            dx = 1.0 / n
            area = 0.01 * 0.01
            vol = dx * area
            mass_v = sum(rr * vol for rr in f["rho"])
            close("VTU mass matches start", mass_v, mass0, 1e-9)
            energy_v = 0.0
            for i in range(n):
                T_i = mix.T_from_p(f["rho"][i], f["p"][i])
                ux, uy, uz = f["U"][i]
                energy_v += f["rho"][i] * (
                    mix.e_mass(T_i, f["rho"][i])
                    + 0.5 * (ux * ux + uy * uy + uz * uz)) * vol
            close("VTU energy matches final report", energy_v, energies[-1], 1e-8)

    # ------------------------------------------------------- gated twin (EOS only)
    twin_src = strip_block(strip_block(clean, "thermoProbe"), "transport")
    check("twin stripped both opt-in blocks",
          "transport" not in twin_src and "thermoProbe" not in twin_src)
    twin_src = twin_src.replace("realGasTransport.vtu", "twin.vtu")
    twin_dir = os.path.join(td, "twin")
    os.makedirs(twin_dir)
    open(os.path.join(twin_dir, "twin.dict"), "w").write(twin_src)
    tout = run("twin.dict", twin_dir)
    check("twin runs", tout.returncode == 0, tout.stderr[:300])
    check("twin has no transport/probe log",
          "compressible transport:" not in tout.stdout
          and "thermoProbe" not in tout.stdout)
    check("twin still declares mixture eos",
          "compressible eos: pengRobinsonMixture" in tout.stdout)
    trows = re.findall(
        r"euler t ([-+0-9.eE]+) mass ([-+0-9.eE]+) mom ([-+0-9.eE]+) "
        r"energy ([-+0-9.eE]+) impulse ([-+0-9.eE]+) pmin ([-+0-9.eE]+) "
        r"pmax ([-+0-9.eE]+) cfl ([-+0-9.eE]+)", tout.stdout)
    check("twin report rows", len(trows) == len(rows))
    if trows:
        te = [float(r[3]) for r in trows]
        check("twin inviscid energy exactly conserved",
              all(abs(e - te[0]) <= 1e-12 * abs(te[0]) for e in te), str(te))
        check("transported final energy below inviscid twin",
              energies[-1] < te[-1], f"transported {energies[-1]} twin {te[-1]}")
    tvtu = os.path.join(twin_dir, "twin.vtu")
    check("twin VTU written", os.path.exists(tvtu))
    if os.path.exists(tvtu):
        a = open(tvtu, "rb").read().decode("latin1")
        check("twin VTU has no mu/kappa fields",
              'Name="mu"' not in a and 'Name="kappa"' not in a)
        check("twin VTU keeps mixture EOS fields",
              all(k in a for k in ('Name="T"', 'Name="c"', 'Name="rho"')))

    # ------------------------------------------------------- alpha arms (pure PR)
    def run_pure(name, alpha_line):
        d = os.path.join(td, name)
        os.makedirs(d, exist_ok=True)
        p = os.path.join(d, "case.dict")
        open(p, "w").write(pure_alpha_case(alpha_line))
        r = run("case.dict", d)
        check(f"pure alpha arm '{name}' runs", r.returncode == 0, r.stderr[:300])
        vp = os.path.join(d, "alphaFinal.vtu")
        if not os.path.exists(vp):
            check(f"pure alpha arm '{name}' VTU written", False)
            return None, r.stdout
        return read_vtu(vp), r.stdout

    arms = {
        "baseline": ("", ("pr", ())),
        "mc": ("    alpha { model mathiasCopeman; c1 0.45; c2 0.12; c3 0.07; }",
               ("mc", (0.45, 0.12, 0.07))),
        "twu": ("    alpha { model twu; L 0.25; M 0.35; K 0.12; }",
                ("twu", (0.25, 0.35, 0.12))),
    }
    alpha_fields = {}
    for name, (line, spec) in arms.items():
        vtu, aout = run_pure(name, line)
        if vtu is None:
            continue
        n, f = vtu
        alpha_fields[name] = f
        fluid = PrFluid(["carbonDioxide"], [1.0],
                        {"carbonDioxide": PURE_CO2["cpA"]},
                        {"carbonDioxide": PURE_CO2["cpB"]},
                        {"carbonDioxide": spec}, None,
                        omega_a=PURE_OMEGA_A, omega_b=PURE_OMEGA_B)
        maxT = maxC = 0.0
        nBelow = nAbove = 0
        for i in range(n):
            rho, p = f["rho"][i], f["p"][i]
            T_i = fluid.T_from_p(rho, p)
            c_i, _ = fluid.c_and_cp(rho, p)
            maxT = max(maxT, abs(f["T"][i] - T_i) / T_i)
            maxC = max(maxC, abs(f["c"][i] - c_i) / c_i)
            if T_i < PURE_CO2["Tc"]:
                nBelow += 1
            else:
                nAbove += 1
        check(f"alpha arm {name}: T re-derived (1e-8)", maxT < 1e-8, f"{maxT:.3g}")
        check(f"alpha arm {name}: c re-derived (1e-8)", maxC < 1e-8, f"{maxC:.3g}")
        if name == "mc":
            # MC Tr>1 arm (alpha=1) and Tr<1 cubic arm both exercised in the field
            check("MC arm exercises Tr<1 and Tr>1 cells", nBelow > 0 and nAbove > 0,
                  f"below {nBelow} above {nAbove}")
        print(f"  pure arm {name}: max rel err T {maxT:.3g} c {maxC:.3g} "
              f"(cells Tr<1 {nBelow}, Tr>=1 {nAbove})")
    if "mc" in alpha_fields and "baseline" in alpha_fields:
        d = max(abs(a - b) / max(abs(b), 1e-30)
                for a, b in zip(alpha_fields["mc"]["c"], alpha_fields["baseline"]["c"]))
        check("MC alpha arm changes the solution vs kappa twin", d > 1e-3, f"max {d:.3g}")
    if "twu" in alpha_fields and "baseline" in alpha_fields:
        d = max(abs(a - b) / max(abs(b), 1e-30)
                for a, b in zip(alpha_fields["twu"]["c"], alpha_fields["baseline"]["c"]))
        check("Twu alpha arm changes the solution vs kappa twin", d > 1e-3, f"max {d:.3g}")

    # ------------------------------------------- transport model variants
    # Every declared conductivity model is priced by a pvt single source at
    # the cell's own (T, v, cp, cv); the checker re-derives the written kappa
    # field independently for each arm. The viscosity-only and stielThodos-only
    # variants also prove the two sub-blocks are independently optional.
    kTc = sum(z * c["Tc"] for z, c in zip(MAIN_Z, mix.comps))
    kPc = sum(z * c["Pc"] for z, c in zip(MAIN_Z, mix.comps))

    def transport_variant(tag, body, expect_mu, expect_kappa, kind):
        d = os.path.join(td, "tv_" + tag)
        os.makedirs(d, exist_ok=True)
        mutated = replace_block_body(clean, "transport", body)
        mutated = mutated.replace("realGasTransport.vtu", f"v_{tag}.vtu")
        open(os.path.join(d, "case.dict"), "w").write(mutated)
        r = run("case.dict", d)
        check(f"transport variant {tag} runs", r.returncode == 0, r.stderr[:300])
        vp = os.path.join(d, f"v_{tag}.vtu")
        if not os.path.exists(vp):
            check(f"transport variant {tag} VTU written", False)
            return
        n, f = read_vtu(vp)
        check(f"variant {tag} mu presence", ("mu" in f) == expect_mu)
        check(f"variant {tag} kappa presence", ("kappa" in f) == expect_kappa)
        if expect_kappa and "kappa" in f:
            maxK = 0.0
            for i in range(n):
                rho, p = f["rho"][i], f["p"][i]
                T = mix.T_from_p(rho, p)
                _, cp_i = mix.c_and_cp(rho, p)
                mu_i = lbc_viscosity(T, mix.M / rho, MAIN_Z, mix.comps)
                if kind == "prandtl":
                    k_i = mu_i * (cp_i / mix.M) / 0.72
                elif kind == "modifiedEucken":
                    cv_i = mix.cv_molar(T, rho)
                    # pvt takes MW in g/mol and converts back to kg/mol, so
                    # the divisor is the molar mass in kg/mol
                    k_i = ((1.32 + 1.77 * RGAS / cv_i) * mu_i * cv_i / mix.M)
                elif kind == "stielThodos":
                    mw_g = mix.M * 1.0e3
                    Xi = (210.0 * kTc ** (1.0 / 6.0)
                          / (math.sqrt(mw_g) * (kPc / KATM) ** (2.0 / 3.0)))
                    k_i = 1.2e-3 * (T / kTc) ** 1.05 / Xi
                else:
                    k_i = eucken_kappa(mu_i, cp_i / mix.M, mix.M)
                maxK = max(maxK, abs(f["kappa"][i] - k_i) / k_i)
            check(f"variant {tag} kappa re-derived (1e-9)", maxK < 1e-9, f"{maxK:.3g}")
            print(f"  transport variant {tag}: kappa max rel err {maxK:.3g}")

    transport_variant("prandtl",
                      "    viscosity    { model lbc; }\n"
                      "    conductivity { model prandtl; Pr 0.72; }",
                      True, True, "prandtl")
    transport_variant("modEucken",
                      "    viscosity    { model lbc; }\n"
                      "    conductivity { model modifiedEucken; }",
                      True, True, "modifiedEucken")
    transport_variant("stiel",
                      "    viscosity    { model lbc; }\n"
                      "    conductivity { model stielThodos; c 1.2e-3; m 1.05; }",
                      True, True, "stielThodos")
    transport_variant("viscOnly", "    viscosity    { model lbc; }",
                      True, False, "none")
    transport_variant("condOnly",
                      "    conductivity { model stielThodos; c 1.2e-3; m 1.05; }",
                      False, True, "stielThodos")

    # --------------------------------------------------------------- refusals
    def refuse(name, mutated, needle):
        d = os.path.join(td, "r_" + name.replace(" ", "_"))
        os.makedirs(d, exist_ok=True)
        p = os.path.join(d, "case.dict")
        open(p, "w").write(mutated)
        r = run("case.dict", d)
        check(f"refuse {name}", r.returncode != 0 and needle in (r.stdout + r.stderr),
              f"rc={r.returncode} needle='{needle}'")

    pure_mc = pure_alpha_case(arms["mc"][0])
    pure_base = pure_alpha_case("")

    refuse("mixture unknown component",
           clean.replace("methane       0.7;", "unobtainium   0.7;"),
           "unknown component 'unobtainium'")
    refuse("composition does not sum to 1",
           clean.replace("methane       0.7;", "methane       0.6;"),
           "composition mole fractions must sum to 1")
    refuse("composition non-positive fraction",
           clean.replace("methane       0.7;", "methane       0.0;"),
           "composition mole fraction for 'methane' must be finite and positive")
    refuse("kij key malformed",
           clean.replace("methane.carbonDioxide 0.0919;",
                         "methane_carbonDioxide 0.0919;"),
           "must be 'componentA.componentB'")
    refuse("kij undeclared component",
           clean.replace("methane.carbonDioxide 0.0919;", "methane.ethane 0.0919;"),
           "names a component that is not in composition{}")
    refuse("kij self pair",
           clean.replace("methane.carbonDioxide 0.0919;", "methane.methane 0.1;"),
           "self-pair")
    refuse("kij magnitude",
           clean.replace("methane.carbonDioxide 0.0919;", "methane.carbonDioxide 1.5;"),
           "|kij| < 1")
    refuse("cp missing component",
           clean.replace("carbonDioxide { cpA 22.26; cpB 0.0598; }", ""),
           "cp{} must declare component 'carbonDioxide'")
    refuse("cpA non-positive",
           clean.replace("cpA 35.69;", "cpA -1;"),
           "cpA must be finite and positive")
    refuse("cp unknown key",
           clean.replace("cpA 35.69; cpB 0.0120;", "cpA 35.69; cpB 0.0120; cpC 1;"),
           "unknown key 'cpC' in cp{}")
    refuse("mixture eos unknown key",
           clean.replace("type pengRobinsonMixture;",
                         "type pengRobinsonMixture; Tc 304.0;"),
           "unknown key 'Tc'")
    refuse("mixture alpha unknown key",
           clean.replace("K 0.12;", "K 0.12; Q 1;"),
           "unknown key 'Q' in alpha{}")
    refuse("mixture alpha unknown model",
           clean.replace("model twu;", "model cubic;"),
           "alpha model 'cubic' is not implemented")
    refuse("pure alpha missing coefficient",
           pure_mc.replace("c3 0.07;", ""), "must declare 'c3'")
    refuse("pure alpha unknown key",
           pure_mc.replace("c1 0.45;", "c1 0.45; foo 1;"),
           "unknown key 'foo' in alpha{}")
    refuse("transport conflicts with viscous",
           clean + "\nviscous { mu 1.0e-3; }\n",
           "transport{} conflicts with viscous{}/heatFlux{}")
    refuse("transport viscosity unknown model",
           clean.replace("model lbc;", "model sutherland;"),
           "transport viscosity model 'sutherland' is not implemented")
    refuse("transport conductivity unknown model",
           clean.replace("model eucken;", "model magic;"),
           "transport conductivity model 'magic' is not implemented")
    refuse("transport prandtl missing Pr",
           clean.replace("model eucken;", "model prandtl;"),
           "transport conductivity model prandtl must declare 'Pr'")
    refuse("transport eucken without viscosity",
           replace_block_body(clean, "transport",
                              "    conductivity { model eucken; }"),
           "consumes mu -- declare transport{ viscosity{ model lbc; }")
    refuse("transport unknown key",
           clean.replace("viscosity    { model lbc; }",
                         "viscosity    { model lbc; }\n    radiation 1;"),
           "unknown key 'radiation' in transport{}")
    refuse("transport without mixture eos",
           pure_base + "\ntransport { viscosity { model lbc; } }\n",
           "transport{} requires eos{ type pengRobinsonMixture")
    refuse("thermoProbe without mixture eos",
           pure_base + ("\nthermoProbe { p 2e5; h 1; Tmin 250; Tmax 600;"
                        " referenceT 298.15; }\n"),
           "thermoProbe{} requires eos{ type pengRobinsonMixture")
    refuse("thermoProbe missing key",
           clean.replace("Tmin       250.0;", ""),
           "thermoProbe{} must declare 'Tmin'")
    refuse("thermoProbe unknown key",
           clean.replace("referenceT 298.15;", "referenceT 298.15; Q 1;"),
           "unknown key 'Q' in thermoProbe{}")
    refuse("thermoProbe bracket miss",
           clean.replace("h          4145.0;", "h          1.0e9;"),
           "phFlash did not converge")
    refuse("thermoProbe non-positive p",
           clean.replace("p          2.0e5;", "p          -5.0;"),
           "thermoProbe p must be finite and positive")

if fails:
    print(f"FAIL ({len(fails)} of {n_checks} checks)")
    for f in fails:
        print(" -", f)
    sys.exit(1)
print(f"PASS: real-gas mixture transport + alpha arms + phFlash probe "
      f"({n_checks} checks)")
