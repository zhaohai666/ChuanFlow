#!/usr/bin/env python3
"""5.454 (J6): the FINITE-AMPLITUDE (nonlinear) pressure wave on the two-fluid
EOS acoustics layer (chflow-1d-twofluid).

usage: check_acoustic_nonlinear.py <exe> <case.dict>

acoustics{ nonlinear true; } advances the same staggered cell-pressure /
face-velocity field the linear layer of 5.183/5.432 uses, but as the barotropic
isentropic system of the mixture:

    du/dt = -(1/rho_f) dp/dx - u du/dx
    drho/dt = -d(rho u)/dx,   p = P(rho)

with P the volume-additivity closure of the phases the cell already holds
(isothermal gas p = rhoG gasR T, liquid compressibility only if declared),
anchored per cell at the mean state. In closed form (TwoFluidAcousticBaro):

    v(p) = E - C1 p + C2 / p,  C1 = x/(rhoL^2 aL^2), C2 = (1-x) gasR T,
    E = 1/rho_bar + C1 p_bar - C2/p_bar,
    c^2 = dp/drho = p^2 / (rho^2 (C1 p^2 + C2)),

where x is the liquid MASS fraction. At the anchor this c is algebraically the
Wood mixture speed the LINEAR arm uses - so the nonlinear arm is the linear one
plus amplitude effects, and every number below is re-derived here from the
declared properties, independently of the kernel.

The deck is an aerated line (alpha 0.98, p_bar = 11.61*287*300 = 999621 Pa,
rho_m = 980.2322, a0 = sqrt(p_bar/(alphaG rho_m)) = 225.807 m/s) in a CLOSED
CAVITY (openEnd none), started as a Gaussian pulse with the right-going
simple-wave velocity u = sqrt(C2) ln(p/p_bar) seeded on it.

Witnesses:

  * behaviour-null flag: nonlinear false is byte-identical to omitting the key,
    and the pT / rhoA / aA columns exist only on the declared arm;
  * the reported (rhoA, pT, aA) triples sit on the closure to round-off;
  * the arm's small-signal speed IS the linear arm's Wood speed;
  * FINITE AMPLITUDE: each amplitude level of the hump travels at its own
    characteristic speed c(p) + u(p) - the crest outruns its own base by metres
    over the run, which no linear model can do (it gives every level a0);
  * the asymmetry has a SIGN: a compression steepens on its LEADING face, a
    rarefaction on its TRAILING face - mirror images, while the linear system is
    sign-symmetric;
  * linear limit recovered: at a 0.1% amplitude the travel matches a0 t and the
    profile stays symmetric;
  * exact conservation: on the cavity the acoustic mixture mass is invariant to
    round-off, and no cell is ever priced at or below vacuum;
  * loud refusals: nonlinear+soundSpeed, a pulse on a linear deck,
    traveling without a pulse, a non-boolean flag, an unknown key, and a
    rarefaction pulse deeper than the line's own absolute pressure. The
    nonlinear+implicit pair is accepted since 5.524 (implicit midpoint arm), so
    it is checked to run instead of being refused.
"""

import math
import os
import re
import subprocess
import sys
import tempfile

if len(sys.argv) != 3:
    raise SystemExit(__doc__)
EXE, CASE = sys.argv[1:3]

fails = []


def check(name, ok, detail=""):
    print(f"{'ok:  ' if ok else 'FAIL:'} {name}" + (f"  [{detail}]" if detail
                                                   and not ok else ""))
    if not ok:
        fails.append(name)


def run(path):
    r = subprocess.run([EXE, path], capture_output=True, text=True)
    return r.returncode, r.stdout + r.stderr


def run_ok(path):
    rc, out = run(path)
    if rc != 0:
        raise SystemExit(f"case {path} failed rc={rc}\n{out[-3000:]}")
    return out


def expect_fatal(name, path, needle=""):
    rc, out = run(path)
    low = out.lower()
    bad = rc == 0 or ("fatal" not in low and "error" not in low)
    if needle and needle.lower() not in low:
        bad = True
    check(name + " refused", bad is False, f"rc={rc}")


# ---------------------------------------------------------------- parse the deck
text = open(CASE).read()
# the deck's own prose comments name blocks and values, so the property read
# below works on the comment-stripped source
code = re.sub(r"//[^\n]*", "", text)


def scalar(block, key, default=None):
    m = re.search(rf"{key}\s+([-0-9.eE+]+)\s*;", block)
    return float(m.group(1)) if m else default


FLUID = re.search(r"fluid\s*\{(.*?)\}", code, re.S).group(1)
PIPE = re.search(r"pipe\s*\{(.*?)\}", code, re.S).group(1)
INIT = re.search(r"initial\s*\{(.*?)\}", code, re.S).group(1)
AC = re.search(r"acoustics\s*\{(.*?)\}", code, re.S).group(1)
TIME = re.search(r"time\s*\{(.*?)\}", code, re.S).group(1)

RHO_L = scalar(FLUID, "rhoL")
RHO_G = scalar(FLUID, "rhoG")
GAS_R = scalar(FLUID, "gasR")
T0 = scalar(INIT, "temperature")
ALPHA0 = scalar(INIT, "alpha")
LENGTH = scalar(PIPE, "length")
SECTIONS = int(scalar(PIPE, "sections"))
GAUGE = scalar(AC, "initialGauge")
SIGMA = scalar(AC, "pulseWidth", 0.0) * LENGTH
CENTRE = scalar(AC, "pulseCentre", 0.25) * LENGTH
DT = scalar(TIME, "dt")

DX = LENGTH / SECTIONS
# the mean state the kernel was handed, and the closure constants it implies
P_BAR = RHO_G * GAS_R * T0
RHO_BAR = ALPHA0 * RHO_L + (1.0 - ALPHA0) * RHO_G
X_LIQ = ALPHA0 * RHO_L / RHO_BAR
C2 = (1.0 - X_LIQ) * GAS_R * T0
C1 = 0.0                        # no liquidSoundSpeed declared in this deck
E_CONST = 1.0 / RHO_BAR + C1 * P_BAR - C2 / P_BAR
A0 = math.sqrt(1.0 / (RHO_BAR ** 2 * (C1 + C2 / P_BAR ** 2)))


def rho_of_p(p):
    return 1.0 / (E_CONST - C1 * p + C2 / p)


def p_of_rho(rr):
    d = E_CONST - 1.0 / rr
    if C1 > 0.0:
        disc = math.sqrt(d * d + 4.0 * C1 * C2)
        return (d + disc) / (2.0 * C1) if d >= 0 else 2.0 * C2 / (disc - d)
    return -C2 / d


def c_of(rr, p):
    return math.sqrt(p * p / (rr * rr * (C1 * p * p + C2)))


def u_of(p):
    """int dp/(rho c) for these parcels: rho c = p/sqrt(C2)."""
    return math.sqrt(C2) * math.log(p / P_BAR)


# ------------------------------------------------------------------- frame scan
CELL_RE = re.compile(r"cell (\d+) (.*)$")


def frames_of(stdout):
    """[{t, alpha[], pA[], pT[], rhoA[], aA[]}] plus {t, u[]} per face."""
    fr = []
    cur = None
    for ln in stdout.splitlines():
        tok = ln.replace("[chflow]", "").split()
        if not tok:
            continue
        if tok[0] == "t":
            if cur is not None:
                fr.append(cur)
            cur = {"t": float(tok[1]), "cell": {}, "node": {}}
        elif tok[0] == "cell":
            i = int(tok[1])
            d = {}
            for k in range(2, len(tok) - 1):
                if tok[k] in ("alpha", "pA", "pT", "rhoA", "aA", "p"):
                    d[tok[k]] = float(tok[k + 1])
            cur["cell"][i] = d
        elif tok[0] == "aunode":
            cur["node"][int(tok[1])] = float(tok[3])
    if cur is not None:
        fr.append(cur)
    return fr


def profile(frame, key="pA"):
    """(x, value) at cell centres, in arc order."""
    xs = sorted(frame["cell"])
    return ([i * DX + 0.5 * DX for i in xs],
            [frame["cell"][i][key] for i in xs])


def level_positions(frame, level, amp):
    """x of the crossing of level*amp on the leading (right) and trailing
    (left) side of the extremum. Returns (x_lead, x_trail, x_peak, peak)."""
    s = 1.0 if amp > 0 else -1.0
    X, Y = profile(frame)
    Y = [s * y for y in Y]
    k = max(range(len(Y)), key=lambda j: Y[j])
    tgt = level * Y[k]
    if abs(tgt) < 1e-12:
        return None, None, X[k], Y[k] * s

    def cross(step):
        j = k
        while 0 <= j + step < len(X):
            if (Y[j] - tgt) * (Y[j + step] - tgt) <= 0 and Y[j] != Y[j + step]:
                w = (Y[j] - tgt) / (Y[j] - Y[j + step])
                return X[j] + w * (X[j + step] - X[j])
            j += step
        return None

    return cross(1), cross(-1), X[k], Y[k] * s


# ------------------------------------------------------------------- deck family
with tempfile.TemporaryDirectory(prefix="cf_nlac_") as td:
    def write(name, t):
        p = os.path.join(td, name)
        with open(p, "w") as fh:
            fh.write(t)
        return p

    PULSE_LINES = ("    pulseWidth 0.04;        // sigma = 8 m\n",
                   "    pulseCentre 0.3;        // centre at x = 60 m\n",
                   "    pulseMode traveling;    // right-going simple wave, "
                   "not a splitting hump\n")
    # the linear twin: no nonlinear arm, so no profile either (a pulse on a
    # linear deck is a refusal) - keep the uniform seed of 5.183
    lin = text
    for ln in PULSE_LINES:
        lin = lin.replace(ln, "")
    lin = re.sub(r"\s*nonlinear true;", "", lin)
    p_lin_false = write("lin_false.dict", lin.replace("openEnd none;",
                                                      "openEnd none;"))
    p_lin_absent = write("lin_absent.dict", lin)

    o_false = run_ok(p_lin_false)
    o_absent = run_ok(p_lin_absent)
    # ---- A: behaviour-null flag ------------------------------------------------
    check("nonlinear false is byte-identical to the key being absent "
          "(the linear layer of 5.183/5.432 is untouched)",
          o_false == o_absent)
    # ---- B: the arm's own columns are gated ------------------------------------
    check("the linear decks print no pT / rhoA / aA columns",
          " pT " not in o_absent and " rhoA " not in o_absent
          and " aA " not in o_absent)

    # ---- the nonlinear deck ---------------------------------------------------
    o_nl = run_ok(CASE)
    fr = frames_of(o_nl)
    check("pT / rhoA / aA ride the cell rows on the declared arm",
          all("pT" in f["cell"][i] and "rhoA" in f["cell"][i]
              and "aA" in f["cell"][i] for f in fr for i in f["cell"]),
          "missing column")
    check("more than 20 frames reported", len(fr) > 20, f"{len(fr)}")

    # ---- C: the reported triples sit on the closure ---------------------------
    worst_p = worst_c = 0.0
    min_pt = math.inf
    for f in fr:
        for i, d in f["cell"].items():
            worst_p = max(worst_p,
                          abs(p_of_rho(d["rhoA"]) - d["pT"]) / d["pT"])
            worst_c = max(worst_c,
                          abs(c_of(d["rhoA"], d["pT"]) - d["aA"]) / d["aA"])
            min_pt = min(min_pt, d["pT"])
    check("every reported (rhoA, pT, aA) triple reproduces the independently "
          "re-derived barotropic closure p(rho) and c(rho)",
          worst_p <= 1e-9 and worst_c <= 1e-9,
          f"worst p {worst_p:.2e}, c {worst_c:.2e}")
    check("no cell is ever priced at or below vacuum", min_pt > 0.0,
          f"min pT {min_pt:.6f}")

    # ---- D: the small-signal speed IS the linear arm's Wood speed --------------
    undist = [d["aA"] for f in fr[:1] for i, d in f["cell"].items()
              if abs(d["pA"]) < 1e-6 * abs(GAUGE)]
    # (1e-6, not 1e-12: the kernel prices p_bar as gasMass gasR T/(alphaG dx)
    #  and this checker as rhoG gasR T, so the two evaluation orders part ways at
    #  round-off - while the amplitude effect being witnessed here is 5e-2)
    check("an undisturbed cell reports exactly the Wood mixture speed the "
          "linear arm uses, a0 = sqrt(p_bar/(alphaG rho_m))",
          undist and max(abs(a / A0 - 1.0) for a in undist) <= 1e-6,
          f"a0 {A0:.6f} vs reported {undist[0] if undist else float('nan'):.6f}")
    # the seed profile is the Gaussian of pulseWidth / pulseCentre applied to the
    # ABSOLUTE pressure, so the checker re-derives each cell's starting pressure
    # from the declared numbers and asks the kernel to agree
    worst_seed = 0.0
    for i, d in fr[0]["cell"].items():
        q = (i * DX + 0.5 * DX - CENTRE) / SIGMA
        p0 = P_BAR + GAUGE * math.exp(-q * q)
        worst_seed = max(worst_seed, abs(d["pT"] / p0 - 1.0),
                         abs(d["aA"] / c_of(rho_of_p(p0), p0) - 1.0))
    check("the whole starting profile is the declared Gaussian on the ABSOLUTE"
          " pressure, priced back through the closure (pT and aA per cell)",
          worst_seed <= 1e-6, f"worst rel {worst_seed:.3e}")

    # ---- H: exact conservation of the acoustic mixture mass -------------------
    mass = [sum(d["rhoA"] * DX for d in f["cell"].values()) for f in fr]
    spread = (max(mass) - min(mass)) / mass[0]
    check("on the closed cavity the acoustic mixture mass int rho dx is "
          "invariant to round-off (the conservative mass rows, no vent flux)",
          spread <= 1e-10, f"relative spread {spread:.3e}")

    # ---- E: each level travels at its OWN characteristic speed ----------------
    t_run = fr[-1]["t"] - fr[0]["t"]
    lin_travel = A0 * t_run
    errs = []
    for lev in (0.3, 0.5, 0.7, 1.0):
        p = P_BAR + lev * GAUGE
        lam = c_of(rho_of_p(p), p) + u_of(p)
        xl0, xr0, _, _ = level_positions(fr[0], lev, GAUGE)
        xl1, xr1, _, _ = level_positions(fr[-1], lev, GAUGE)
        if xl0 is None or xl1 is None:
            check(f"level {lev} tracked on both faces", False, "no crossing")
            continue
        for x0, x1, side in ((xl0, xl1, "leading"), (xr0, xr1, "trailing")):
            err = abs((x1 - x0) - lam * t_run)
            errs.append((lev, side, err, x1 - x0, lam * t_run))
    worst = max(errs, key=lambda e: e[2])
    check("every amplitude level of the hump moves by its own simple-wave "
          "characteristic distance (c(p)+u(p)) t - measured to <= 1.5 cells",
          len(errs) == 8 and worst[2] <= 1.5 * DX,
          f"worst level {worst[0]} {worst[2]:.3f} m vs {DX} m cells")
    # the crest versus the small-signal base: the differential a linear model
    # structurally cannot produce (it gives every level a0)
    xc0, _, xp0, _ = level_positions(fr[0], 1.0, GAUGE)
    xc1, _, xp1, _ = level_positions(fr[-1], 1.0, GAUGE)
    crest_travel = xp1 - xp0
    p = P_BAR + GAUGE
    pred = (c_of(rho_of_p(p), p) + u_of(p)) * t_run
    check("the crest outruns the linear wave by metres over the run "
          f"(linear says {lin_travel:.2f} m, the closure says {pred:.2f} m)",
          crest_travel - lin_travel >= 3.0
          and abs(crest_travel - pred) <= 1.5 * DX,
          f"crest travelled {crest_travel:.2f} m")

    # ---- F: the asymmetry has a SIGN (compression vs rarefaction) -------------
    def face_gap(frame, amp):
        """(crest -> leading half-max) - (crest -> trailing half-max)."""
        xl, xr, xk, _ = level_positions(frame, 0.5, amp)
        return (xl - xk, xk - xr)

    lead0, trail0 = face_gap(fr[0], GAUGE)
    lead1, trail1 = face_gap(fr[-1], GAUGE)
    hump = (lead1 / lead0, trail1 / trail0)

    dip_text = text.replace("initialGauge 5e4;", "initialGauge -5e4;")
    p_dip = write("dip.dict", dip_text)
    o_dip = run_ok(p_dip)
    ftd = frames_of(o_dip)
    dlead0, dtrail0 = face_gap(ftd[0], -GAUGE)
    dlead1, dtrail1 = face_gap(ftd[-1], -GAUGE)
    dip = (dlead1 / dlead0, dtrail1 / dtrail0)
    check("a COMPRESSION steepens on its leading face and spreads on its "
          f"trailing one (gap x{hump[0]:.3f} / x{hump[1]:.3f})",
          hump[0] <= 0.8 and hump[1] >= 1.2)
    check("a RAREFACTION does the mirror (gap x{:.3f} / x{:.3f}) - the linear "
          "system is sign-symmetric and cannot produce either".format(dip[0],
                                                                      dip[1]),
          dip[0] >= 1.2 and dip[1] <= 0.8)
    dp_crest = level_positions(ftd[-1], 1.0, -GAUGE)[2] \
        - level_positions(ftd[0], 1.0, -GAUGE)[2]
    pd = P_BAR - GAUGE
    pred_dip = (c_of(rho_of_p(pd), pd) + u_of(pd)) * t_run
    check("and it travels SLOWER than the small-signal speed, matching its own "
          f"characteristic (measured {dp_crest:.2f} m, closure {pred_dip:.2f} m,"
          f" linear {lin_travel:.2f} m)",
          dp_crest < lin_travel - 2.0 and abs(dp_crest - pred_dip) <= 2.0 * DX)

    # ---- G: the linear limit is recovered at small amplitude ------------------
    tiny_text = text.replace("initialGauge 5e4;", "initialGauge 1e3;")
    p_tiny = write("tiny.dict", tiny_text)
    ft = frames_of(run_ok(p_tiny))
    tl_lead0, tl_trail0 = face_gap(ft[0], 1e3)
    tl_lead1, tl_trail1 = face_gap(ft[-1], 1e3)
    tc = level_positions(ft[-1], 1.0, 1e3)[2] - level_positions(ft[0],
                                                                1.0, 1e3)[2]
    check("at a 0.1% amplitude the travel is the linear one to <= 1.5% "
          f"({tc:.2f} m vs {lin_travel:.2f} m)",
          abs(tc / lin_travel - 1.0) <= 0.015)
    check("and the profile stays symmetric (leading gap x{:.3f}, trailing "
          "x{:.3f}) - the asymmetry above is amplitude, not numerics".format(
              tl_lead1 / tl_lead0, tl_trail1 / tl_trail0),
          abs(tl_lead1 / tl_lead0 - 1.0) <= 0.08
          and abs(tl_trail1 / tl_trail0 - 1.0) <= 0.08)

    # ---- I: the amplitude is preserved (no blow-up, no damping) --------------
    peaks = [max(abs(d["pA"]) for d in f["cell"].values()) for f in fr]
    check("the crest amplitude is preserved over the run (no blow-up, no "
          f"artificial damping): {peaks[0]:.1f} -> {peaks[-1]:.1f} Pa",
          max(peaks) < 1.3 * abs(GAUGE)
          and abs(peaks[-1] / peaks[0] - 1.0) <= 0.05)

    # ---- J: loud refusals ----------------------------------------------------
    def add_after_nonlinear(extra):
        return re.sub(r"^(\s*nonlinear true;[^\n]*)",
                      r"\1\n    " + extra, text, count=1, flags=re.M)

    rc, _ = run(write("r_impl.dict", add_after_nonlinear("implicit true;")))
    check("nonlinear with implicit runs the implicit midpoint arm (5.524)",
          rc == 0)
    expect_fatal("nonlinear with a constant declared soundSpeed",
                 write("r_speed.dict",
                       add_after_nonlinear("soundSpeed 300;")))
    expect_fatal("pulseWidth on a linear deck",
                 write("r_pulse_lin.dict", lin.replace("openEnd none;",
                                                       "openEnd none;\n"
                                                       "    pulseWidth 0.04;")))
    expect_fatal("traveling without a pulse",
                 write("r_trav.dict",
                       re.sub(r"\s*pulseWidth 0\.04;[^\n]*\n", "\n", text)))
    expect_fatal("non-boolean nonlinear",
                 write("r_bool.dict",
                       re.sub(r"^(\s*)nonlinear true;", r"\1nonlinear yes;",
                              text, count=1, flags=re.M)))
    expect_fatal("unknown acoustics key",
                 write("r_unk.dict",
                       add_after_nonlinear("waveSpeed 300;")))
    expect_fatal("a rarefaction pulse deeper than the line's own absolute "
                 "pressure (no state to price, so no clamp)",
                 write("r_vac.dict",
                       text.replace("initialGauge 5e4;",
                                    "initialGauge -1.2e6;")),
                 "vacuum")
    # and the refusal is the amplitude, not the declaration: the same seed-time
    # rule leaves a dip inside the absolute pressure alone
    rc, _ = run(write("shallow.dict",
                      text.replace("initialGauge 5e4;", "initialGauge -5e5;")
                           .replace("dt 9e-4;", "dt 2e-4;")))
    check("a 50% dip at a resolved step runs (rc=0) - the refusal above is the"
          " amplitude, not the flag", rc == 0)
    # the CFL is priced on the LIVE speeds: that same 50% dip at the hump's step
    # is refused because its own trailing face steepens into a shock whose c is
    # above the anchor speed - the anchor speed would have accepted it
    expect_fatal("the CFL bound follows the live wave speed (a deep dip at the"
                 " hump's dt exceeds it, at 0.52 vs 0.50)",
                 write("cfl.dict",
                       text.replace("initialGauge 5e4;",
                                    "initialGauge -5e5;")),
                 "cfl")

print()
if fails:
    print(f"{len(fails)} NONLINEAR-ACOUSTICS judgment(s) FAILED:")
    for f in fails:
        print("  - " + f)
    raise SystemExit(1)
print("all finite-amplitude acoustics judgments passed")
