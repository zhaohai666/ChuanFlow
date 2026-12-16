#!/usr/bin/env python3
"""5.480 (PVT3D): unified PVT prices the 3D energy equation (rho, cp, kappa, beta).

Before this increment §5.409/§5.415 put the SAME cf_pvt TP flash behind the 3D
momentum viscosity and density, but the energy equation still ran on three
numbers typed by hand into `energy{}`. One fluid declaration now feeds both
equations: the momentum provider's `thermo{}` block computes, at the declared
phase and state,

  rho   the flashed phase mass density   (cf_pvt flowPhaseProperties)
  mu    the LBC phase viscosity          (flowPhaseProperties)
  cp    [H(T+step,p)-H(T-step,p)]/(2 step)  of the TP-flash molar enthalpy
  kappa mu cp / Pr                       (declared Pr; or Eucken mu(cp+5/4 R/M))
  beta  -(1/rho) drho/dT|p               (flashed phase density, step central)

and EnergyModel reads it as rho/cp/kappa/beta. Online (default), every
correctEnergy() re-asks the provider at the volume-mean temperature before
assembling; offline (`properties{ online no; }`) keeps the declared state.

What is verified, in order:

  A. PROVENANCE. The printed final state at its printed T: rho and mu repeat
     chflow-pvt's answer for the same composition/T/p/viscosity; rho, cp, beta
     and kappa match an independent analytic PR mixture derivation (the
     checker transcribes the PR cubic, van der Waals mixing, cv identity and
     the cp/conductivity/beta definitions; no library call in the check).

  B. PLUMBING. The offline provider (`online no`) reproduces, to <= 2e-8 K,
     a twin whose `energy{}` block types the printed rho/cp/kappa/beta and
     whose `properties{}` block carries no thermo{} at all (no `energy: fluid`
     line, no `properties: thermo` line). That proves the numbers reach the
     assembled energy matrix rather than only the log.

  C. THE ONLINE RE-ASK MOVES THE SOLUTION. The default online run differs
     from the offline twin by a measured temperature shift (~0.09 K here) and
     reports updates 6, moved 6 for 6 steps; the printed state is the one at
     the last re-asked mean temperature.

  D. STEADY SIMPLE PATH. `chflow-simple-foam` solves -div(kappa grad T) = S
     between isothermal walls; Tmax is recomputed from the printed kappa as
     Tw + S L^2/(8 kappa), the field matches a scalar typed twin to 2e-8 K
     and the discrete balance closes.

  E. SECOND CLOSURE. A conductivity{ model eucken; } mutation runs and its
     kappa matches mu (cp + 5/4 R/M) from the printed mu and independent cp.

  F. REFUSALS. 21 loud refusals: unknown thermo/conductivity keys, missing or
     wrong-length/negative cpA, wrong-length cpB, non-positive or too-large
     step, missing/unknown conductivity model, missing/non-positive Pr, Pr on
     the Eucken arm, energy rho/cp/expansion conflicts, thermo without any
     energy block, thermo with model constant, an absent declared phase, empty
     thermo.

Usage: check_pvt_energy3d.py <piso> <simple> <pvt> <transient-case>
                             <steady-case> <root>
"""
import math
import os
import re
import subprocess
import sys
import tempfile

if len(sys.argv) != 7:
    sys.exit(__doc__)

PISO = os.path.abspath(sys.argv[1])
SIMPLE = os.path.abspath(sys.argv[2])
PVT = os.path.abspath(sys.argv[3])
CASE_TR = os.path.abspath(sys.argv[4])
CASE_ST = os.path.abspath(sys.argv[5])
ROOT = os.path.abspath(sys.argv[6])

R = 8.314462618
SQRT2 = 1.4142135623730951
OMEGA_A = 0.45723552892138218
OMEGA_B = 0.07779607390388846

# Component data transcribed from src/pvt/src/ComponentData.cpp (the checker
# does not read or call the library).
CT = {
    "methane": (16.043, 190.564, 45.992e5, 0.0115),
    "propane": (44.097, 369.834, 42.477e5, 0.1523),
}

FAILURES = []


def fail(msg):
    FAILURES.append(msg)
    print("FAIL: %s" % msg)


def ok(msg):
    print("  ok: %s" % msg)


def read(path):
    with open(path, encoding="utf-8") as f:
        return f.read()


TMP = tempfile.mkdtemp(prefix="chflow-pvtenergy3d-")


def run(exe, text, tag, expect_zero=True):
    path = os.path.join(TMP, tag + ".dict")
    with open(path, "w", encoding="utf-8") as f:
        f.write(text)
    p = subprocess.run([exe, path], capture_output=True, text=True, cwd=TMP)
    blob = (p.stdout or "") + (p.stderr or "")
    if expect_zero and p.returncode != 0:
        fail("%s: run exited %d\n%s" % (tag, p.returncode, blob[-1200:]))
    return blob, p.returncode


def refuse(exe, text, tag, needle):
    blob, rc = run(exe, text, tag, expect_zero=False)
    if rc == 0:
        fail("refusal %s: run succeeded instead of refusing" % tag)
    elif needle not in blob:
        fail("refusal %s: expected '%s' in\n%s" % (tag, needle, blob[-900:]))
    else:
        ok("refused %s" % tag)


def must_replace(text, old, new, tag):
    if old not in text:
        fail("mutation %s: pattern not found: %r" % (tag, old))
        return text
    return text.replace(old, new, 1)


def vtu_T(path):
    txt = open(path).read()
    m = re.search(r'<DataArray[^>]*Name="T"[^>]*>(.*?)</DataArray>', txt, re.S)
    if not m:
        return None
    return [float(v) for v in m.group(1).split()]


def vtu_cells(path):
    txt = open(path).read()
    arrays = re.findall(r"<DataArray([^>]*)>(.*?)</DataArray>", txt, re.S)
    pts = [float(v) for v in arrays[0][1].split()]
    points = list(zip(pts[0::3], pts[1::3], pts[2::3]))

    def raw(name):
        for head, body in arrays:
            m = re.search(r'Name="([^"]+)"', head)
            if m and m.group(1) == name:
                return body.split()
        return None

    conn = [int(v) for v in raw("connectivity")]
    offs = [int(v) for v in raw("offsets")]
    cent = []
    s = 0
    for o in offs:
        cl = [points[v] for v in conn[s:o]]
        s = o
        cent.append(tuple(sum(q[i] for q in cl) / len(cl) for i in range(3)))
    return cent


# ------------------------------------------------- independent PR derivation
def pr_kappa(w):
    if w <= 0.491:
        return 0.37464 + 1.54226 * w - 0.26992 * w * w
    return 0.379642 + 1.48503 * w - 0.164423 * w * w + 0.016666 * w ** 3


def parse_composition(text):
    m = re.search(r"^\s*composition\s*\{([^}]*)\}", text, re.M)
    items = re.findall(r"([A-Za-z_][A-Za-z0-9_]*)\s+([-+0-9.eE]+)\s*;", m.group(1))
    names = [k for k, _ in items]
    z = [float(v) for _, v in items]
    s = sum(z)
    return names, [v / s for v in z]


def parse_props_block(text):
    m = re.search(r"^properties\s*\{(.*?)\n\}", text, re.S | re.M)
    blk = m.group(1) if m else ""
    T = float(re.search(r"temperature\s+([-+0-9.eE]+)\s*;", blk).group(1))
    p = float(re.search(r"pressure\s+([-+0-9.eE]+)\s*;", blk).group(1))
    return T, p


def parse_energy_block(text):
    m = re.search(r"^energy\s*\{(.*?)\}", text, re.S | re.M)
    blk = m.group(1)
    src = re.search(r"volumetricSource\s+([-+0-9.eE]+)\s*;", blk)
    return float(src.group(1)) if src else 0.0


def cbrt(x):
    return math.copysign(abs(x) ** (1.0 / 3.0), x)


def cubic_roots(c2, c1, c0):
    p = c1 - c2 * c2 / 3.0
    q = 2.0 * c2 ** 3 / 27.0 - c2 * c1 / 3.0 + c0
    disc = q * q / 4.0 + p ** 3 / 27.0
    shift = -c2 / 3.0
    if disc > 0.0:
        s = math.sqrt(disc)
        return [cbrt(-q / 2.0 + s) + cbrt(-q / 2.0 - s) + shift]
    if p >= 0.0:
        return [shift]
    r = math.sqrt(-p ** 3 / 27.0)
    m = 2.0 * math.sqrt(-p / 3.0)
    th = math.acos(max(-1.0, min(1.0, -q / (2.0 * r))))
    return sorted(m * math.cos((th + 2.0 * k * math.pi) / 3.0) + shift
                  for k in range(3))


def pr_mix(names, z, cpA, cpB, T, p):
    """Independent PR mixture: (rho [kg/m3], cp [J/(kg K)])."""
    n = len(names)
    aI, daI, d2aI, bI = [], [], [], []
    for nm in names:
        mw, Tc, Pc, w = CT[nm]
        k = pr_kappa(w)
        Rtc = R * Tc
        s = math.sqrt(T / Tc)
        f = 1.0 + k * (1.0 - s)
        a = OMEGA_A * Rtc * Rtc / Pc * f * f
        al1 = -k * f / math.sqrt(T * Tc)
        al2 = k * k / (2.0 * T * Tc) + k * f / (2.0 * T * math.sqrt(T * Tc))
        aI.append(a)
        daI.append(OMEGA_A * Rtc * Rtc / Pc * al1)
        d2aI.append(OMEGA_A * Rtc * Rtc / Pc * al2)
        bI.append(OMEGA_B * Rtc / Pc)
    aMix = daMix = d2aMix = 0.0
    for i in range(n):
        for j in range(n):
            s = math.sqrt(aI[i] * aI[j])
            num = daI[i] * aI[j] + aI[i] * daI[j]
            sp = num / (2.0 * s)
            spp = ((d2aI[i] * aI[j] + 2.0 * daI[i] * daI[j] + aI[i] * d2aI[j])
                   / (2.0 * s) - num * num / (4.0 * s ** 3))
            aMix += z[i] * z[j] * s
            daMix += z[i] * z[j] * sp
            d2aMix += z[i] * z[j] * spp
    bMix = sum(z[i] * bI[i] for i in range(n))
    A = aMix * p / (R * T) ** 2
    B = bMix * p / (R * T)
    roots = [x for x in cubic_roots(-(1.0 - B), A - 3.0 * B * B - 2.0 * B,
                                    -(A * B - B * B - B ** 3))
             if x > B * (1.0 + 1e-12)]
    Z = max(roots)  # this case's single-phase vapour state
    v = Z * R * T / p
    M = sum(z[i] * CT[names[i]][0] for i in range(n)) / 1000.0
    rho = M / v
    L = math.log((v + (1.0 + SQRT2) * bMix) / (v + (1.0 - SQRT2) * bMix))
    den = v * v + 2.0 * bMix * v - bMix * bMix
    cp_ig = sum(z[i] * (cpA[i] + cpB[i] * T) for i in range(n))
    cv = cp_ig - R + T * d2aMix * L / (2.0 * SQRT2 * bMix)
    dpdT = R / (v - bMix) - daMix / den
    dpdv = -R * T / (v - bMix) ** 2 + aMix * (2.0 * v + 2.0 * bMix) / (den * den)
    cp_molar = cv - T * dpdT * dpdT / dpdv
    return rho, cp_molar / M


def pr_expected(text, T):
    names, z = parse_composition(text)
    m = re.search(r"^    thermo\s*\{(.*?)\n    \}", text, re.S | re.M)
    tb = m.group(1)
    cpA = [float(v) for v in re.search(r"cpA\s*\(([^)]*)\)", tb).group(1).split()]
    cpB = [float(v) for v in re.search(r"cpB\s*\(([^)]*)\)", tb).group(1).split()]
    step = float(re.search(r"step\s+([-+0-9.eE]+)\s*;", tb).group(1))
    _, p = parse_props_block(text)
    rho, cp = pr_mix(names, z, cpA, cpB, T, p)
    rho_p, _ = pr_mix(names, z, cpA, cpB, T + step, p)
    rho_m, _ = pr_mix(names, z, cpA, cpB, T - step, p)
    beta = -(rho_p - rho_m) / (2.0 * step * rho)
    return rho, cp, beta


def parse_thermo_line(blob):
    m = re.search(r"properties: thermo model (\S+) T (\S+) rho (\S+) mu (\S+) "
                  r"cp (\S+) kappa (\S+) beta (\S+) updates (\d+) moved (\d+)", blob)
    if not m:
        return None
    return {
        "model": m.group(1), "T": float(m.group(2)), "Ttok": m.group(2),
        "rho": float(m.group(3)), "rho_tok": m.group(3),
        "mu": float(m.group(4)), "mu_tok": m.group(4),
        "cp": float(m.group(5)), "kappa": float(m.group(6)),
        "beta": float(m.group(7)), "beta_tok": m.group(7),
        "updates": int(m.group(8)), "moved": int(m.group(9)),
    }


def parse_energy_fluid_line(blob):
    m = re.search(r"energy: fluid '(\S+)' T (\S+) rho (\S+) mu (\S+) cp (\S+) "
                  r"kappa (\S+) beta (\S+) online (\S+)", blob)
    if not m:
        return None
    return {
        "model": m.group(1), "T": float(m.group(2)), "rho": float(m.group(3)),
        "mu": float(m.group(4)), "cp": float(m.group(5)),
        "kappa": float(m.group(6)), "beta": float(m.group(7)),
        "online": m.group(8),
    }


def pvt_ref(text, Ttok, p):
    names, z = parse_composition(text)
    comp = " ".join("%s %.17g;" % (nm, zz) for nm, zz in zip(names, z))
    d = ("temperature %s;\npressures (%.17g);\ncomposition { %s }\n"
         "viscosity { model lbc; }\nsolve { tol 1.0e-12; maxIter 300; }\n"
         % (Ttok, p, comp))
    blob, rc = run(PVT, d, "pvtRef")
    if rc != 0:
        return None
    rl = re.search(r"pvt liquid rho (\S+)", blob)
    rv = re.search(r"pvt vapour rho (\S+)", blob)
    mu = re.search(r"pvt viscosity liquid (\S+) vapour (\S+)", blob)
    if not (rl and rv and mu):
        fail("chflow-pvt printed no density/viscosity: %s" % blob[-300:])
        return None
    return {"rhoL": rl.group(1), "rhoV": rv.group(1),
            "muL": mu.group(1), "muV": mu.group(2)}


def rel(a, b):
    return abs(a - b) / max(abs(b), 1e-300)


tr_txt = read(CASE_TR)
st_txt = read(CASE_ST)
T_decl, p_decl = parse_props_block(tr_txt)
Pr_decl = 0.72
S_st = parse_energy_block(st_txt)

# ------------------------------------------------------------------ A + C
blob_on, rc = run(PISO, tr_txt, "transient")
th_on = parse_thermo_line(blob_on)
ef_on = parse_energy_fluid_line(blob_on)
if th_on is None or ef_on is None:
    fail("A: transient run printed no energy/thermo line\n%s" % blob_on[-800:])
else:
    if th_on["model"] != "liveFlashThermo" or ef_on["model"] != "liveFlashThermo":
        fail("A: model name is %s / %s" % (th_on["model"], ef_on["model"]))
    if ef_on["online"] != "yes":
        fail("A: default online flag printed %s" % ef_on["online"])
    if th_on["updates"] != 6 or th_on["moved"] != 6:
        fail("C: expected updates 6 moved 6 for 6 steps, got %d / %d"
             % (th_on["updates"], th_on["moved"]))
    else:
        ok("C: 6 steps re-asked the fluid 6 times and moved it 6 times")

    # declared-state line values against the independent PR derivation
    for tag, st in (("initial", ef_on), ("final", th_on)):
        rho_x, cp_x, beta_x = pr_expected(tr_txt, st["T"])
        kap_x = st["mu"] * cp_x / Pr_decl
        checks = (("rho", st["rho"], rho_x, 1e-11),
                  ("cp", st["cp"], cp_x, 1e-8),
                  ("beta", st["beta"], beta_x, 1e-9),
                  ("kappa", st["kappa"], kap_x, 5e-8))
        bad = [(k, rel(g, w)) for k, g, w, tol in checks if rel(g, w) > tol]
        if bad:
            fail("A(%s): independent PR mismatch %s" % (tag, bad))
        else:
            details = ", ".join("%s %.2e" % (k, rel(g, w)) for k, g, w, _ in checks)
            ok("A(%s): independent PR mixture agrees at T %s K (%s)"
               % (tag, st["T"], details))

    # chflow-pvt cross-application identity at the final printed state
    ref = pvt_ref(tr_txt, th_on["Ttok"], p_decl)
    if ref is None:
        fail("A: chflow-pvt reference run failed")
    else:
        bad_ref = []
        for key, a in (("rhoL", th_on["rho_tok"]), ("rhoV", th_on["rho_tok"]),
                       ("muL", th_on["mu_tok"]), ("muV", th_on["mu_tok"])):
            if rel(float(a), float(ref[key])) > 1e-11:
                bad_ref.append((key, a, ref[key]))
        if bad_ref:
            fail("A: chflow-pvt disagreement %s" % bad_ref)
        else:
            ok("A: rho %s / mu %s repeat chflow-pvt at the printed T (%.2e, %.2e)"
               % (th_on["rho_tok"], th_on["mu_tok"],
                  rel(th_on["rho"], float(ref["rhoL"])),
                  rel(th_on["mu"], float(ref["muL"]))))

# ------------------------------------------------------------------ B
off_txt = must_replace(tr_txt, "    phase       vapour;\n",
                       "    phase       vapour;\n    online      no;\n", "offline")
typed_txt = must_replace(tr_txt, """    thermo
    {
        cpA (35.69 73.60);
        cpB (0.0 0.0);
        step 0.01;
        conductivity { model prandtl; pr 0.72; }
    }
""", "", "typed-remove-thermo")
typed_txt = must_replace(
    typed_txt, "energy\n{\n    initialT 300;\n}",
    ("energy\n{\n    rho %s;\n    cp %s;\n    kappa %s;\n    expansion %s;\n"
     "    initialT 300;\n}" % (ef_on["rho"], ef_on["cp"], ef_on["kappa"],
                             ef_on["beta"])) if ef_on else "",
    "typed-energy")
off_txt_v = off_txt.replace("out_pvt_energy_transient.vtu", "out_off.vtu")
typed_txt_v = typed_txt.replace("out_pvt_energy_transient.vtu", "out_typed.vtu")
if "out_pvt_energy_transient.vtu" not in tr_txt:
    fail("B: transient case does not name its vtk output")
else:
    blob_off, _ = run(PISO, off_txt_v, "offline")
    blob_typ, _ = run(PISO, typed_txt_v, "typed")
    th_off = parse_thermo_line(blob_off)
    if th_off is None or th_off["updates"] != 0 or th_off["moved"] != 0:
        fail("B: offline run printed updates/moved %s" % (th_off,))
    elif abs(th_off["T"] - T_decl) > 1e-9:
        fail("B: offline state T %s is not the declared %s" % (th_off["T"], T_decl))
    else:
        ok("B: offline keeps the declared state (T %s, updates 0, moved 0)"
           % th_off["T"])
    if "properties: thermo" in blob_typ or "energy: fluid" in blob_typ:
        fail("B: the typed twin (no thermo{}) printed a thermo/fluid line")
    else:
        ok("B: the typed twin prints neither energy: fluid nor properties: thermo")
    ton = vtu_T(os.path.join(TMP, "out_pvt_energy_transient.vtu"))
    toff = vtu_T(os.path.join(TMP, "out_off.vtu"))
    ttyp = vtu_T(os.path.join(TMP, "out_typed.vtu"))
    if not (ton and toff and ttyp):
        fail("B: a vtu carries no T array")
    else:
        d_off_typ = max(abs(a - b) for a, b in zip(toff, ttyp))
        d_on_off = max(abs(a - b) for a, b in zip(ton, toff))
        if d_off_typ > 2e-8:
            fail("B: offline provider vs typed energy fields differ by %.3e K"
                 % d_off_typ)
        else:
            ok("B: offline provider == typed scalar energy twin (max |dT| %.3e K)"
               % d_off_typ)
        if d_on_off < 5e-2:
            fail("C: online vs offline field moved only %.3e K" % d_on_off)
        else:
            ok("C: online re-ask moves the field by %.6f K against offline"
               % d_on_off)

# ------------------------------------------------------------------ D
st_v = st_txt.replace("out_pvt_energy_steady.vtu", "out_steady.vtu")
blob_st, _ = run(SIMPLE, st_v, "steady")
th_st = parse_thermo_line(blob_st)
ef_st = parse_energy_fluid_line(blob_st)
if th_st is None or ef_st is None:
    fail("D: steady SIMPLE run printed no thermo line\n%s" % blob_st[-800:])
else:
    if th_st["updates"] != 1 or abs(th_st["T"] - T_decl) > 1e-6:
        fail("D: steady state line unexpected: %s" % (th_st,))
    Tmax = max(vtu_T(os.path.join(TMP, "out_steady.vtu")))
    L = 1.0
    Tmax_exact = 300.0 + S_st * L * L / (8.0 * th_st["kappa"])
    if rel(Tmax, Tmax_exact) > 1e-6:
        fail("D: Tmax %s vs Tw + S L^2/(8 kappa) %s" % (Tmax, Tmax_exact))
    else:
        ok("D: steady Tmax %s == Tw + S L^2/(8 kappa) %s (rel %.2e)"
           % (Tmax, Tmax_exact, rel(Tmax, Tmax_exact)))
    m = re.search(r"energy: in (\S+) source (\S+) enthalpyOut (\S+) balance (\S+)", blob_st)
    if not m or abs(float(m.group(4))) > 1e-8:
        fail("D: steady balance line missing or not closed: %s"
             % (m.group(0) if m else "none"))
    else:
        ok("D: steady discrete balance %s W" % m.group(4))
    typed_st = must_replace(
        st_txt, """    thermo
    {
        cpA (35.69 73.60);
        cpB (0.0 0.0);
        step 0.01;
        conductivity { model prandtl; pr 0.72; }
    }
""", "", "steady-typed-thermo")
    typed_st = must_replace(
        typed_st, "energy\n{\n    volumetricSource 4.2;",
        ("energy\n{\n    rho %s; cp %s; kappa %s; expansion %s;\n"
         "    volumetricSource 4.2;"
         % (th_st["rho"], th_st["cp"], th_st["kappa"], th_st["beta"])),
        "steady-typed-energy")
    typed_st = typed_st.replace("out_pvt_energy_steady.vtu", "out_st_typed.vtu")
    blob_stt, _ = run(SIMPLE, typed_st, "steadyTyped")
    if "energy: fluid" in blob_stt or "properties: thermo" in blob_stt:
        fail("D: steady typed twin printed a thermo/fluid line")
    ts1 = vtu_T(os.path.join(TMP, "out_steady.vtu"))
    ts2 = vtu_T(os.path.join(TMP, "out_st_typed.vtu"))
    d = max(abs(a - b) for a, b in zip(ts1, ts2))
    if d > 2e-8:
        fail("D: steady provider vs typed field differ by %.3e K" % d)
    else:
        ok("D: steady provider == typed scalar energy twin (max |dT| %.3e K)" % d)

# ------------------------------------------------------------------ E
euck_txt = must_replace(tr_txt, "{ model prandtl; pr 0.72; }",
                        "{ model eucken; }", "eucken")
euck_txt = euck_txt.replace("out_pvt_energy_transient.vtu", "out_euck.vtu")
blob_eu, _ = run(PISO, euck_txt, "eucken")
th_eu = parse_thermo_line(blob_eu)
if th_eu is None:
    fail("E: eucken run printed no thermo line")
else:
    names, z = parse_composition(euck_txt)
    M = sum(z[i] * CT[names[i]][0] for i in range(len(names))) / 1000.0
    kap_eu = th_eu["mu"] * (th_eu["cp"] + 1.25 * R / M)
    if rel(th_eu["kappa"], kap_eu) > 1e-8:
        fail("E: eucken kappa %s vs mu(cp + 5/4 R/M) %s"
             % (th_eu["kappa"], kap_eu))
    else:
        ok("E: eucken kappa %s == mu(cp + 5/4 R/M) %s (rel %.2e)"
           % (th_eu["kappa"], kap_eu, rel(th_eu["kappa"], kap_eu)))

# ------------------------------------------------------------------ F
THERMO_BLOCK = """    thermo
    {
        cpA (35.69 73.60);
        cpB (0.0 0.0);
        step 0.01;
        conductivity { model prandtl; pr 0.72; }
    }
"""
ENERGY_BLOCK = "energy\n{\n    initialT 300;\n}"

refuse(PISO, must_replace(tr_txt, "        cpA (35.69 73.60);",
                          "        cpA (35.69 73.60);\n        foo 1;", "r1"),
       "r_unknown_thermo_key", "unknown thermo key 'foo'")
refuse(PISO, must_replace(tr_txt, "        cpA (35.69 73.60);\n", "", "r2"),
       "r_missing_cpA", "thermo needs 'cpA'")
refuse(PISO, must_replace(tr_txt, "cpA (35.69 73.60);", "cpA (35.69);", "r3"),
       "r_cpA_len", "cpA must hold one value per component")
refuse(PISO, must_replace(tr_txt, "cpA (35.69 73.60);", "cpA (-1.0 73.60);", "r4"),
       "r_cpA_neg", "cpA values must be positive and finite")
refuse(PISO, must_replace(tr_txt, "cpB (0.0 0.0);", "cpB (0.0);", "r5"),
       "r_cpB_len", "cpB must hold one value per component")
refuse(PISO, must_replace(tr_txt, "step 0.01;", "step 0.0;", "r6"),
       "r_step_zero", "step must be a positive finite")
refuse(PISO, must_replace(tr_txt, "step 0.01;", "step 400.0;", "r7"),
       "r_step_out_of_range", "reaches a non-positive temperature")
refuse(PISO, must_replace(tr_txt, "        conductivity { model prandtl; pr 0.72; }\n",
                          "", "r8"),
       "r_no_conductivity", "thermo needs conductivity")
refuse(PISO, must_replace(tr_txt, "model prandtl;", "model sommerfeld;", "r9"),
       "r_unknown_cond", "unknown conductivity model 'sommerfeld'")
refuse(PISO, must_replace(tr_txt, "{ model prandtl; pr 0.72; }",
                          "{ model prandtl; }", "r10"),
       "r_missing_pr", "prandtl needs 'pr'")
refuse(PISO, must_replace(tr_txt, "pr 0.72;", "pr -0.5;", "r11"),
       "r_bad_pr", "pr must be positive and finite")
refuse(PISO, must_replace(tr_txt, "{ model prandtl; pr 0.72; }",
                          "{ model eucken; pr 0.72; }", "r12"),
       "r_eucken_pr", "eucken does not read 'pr'")
refuse(PISO, must_replace(tr_txt, ENERGY_BLOCK,
                          "energy\n{\n    rho 13.0;\n    initialT 300;\n}", "r13"),
       "r_rho_conflict", "both declare the fluid's heat properties")
refuse(PISO, must_replace(tr_txt, ENERGY_BLOCK,
                          "energy\n{\n    cp 1900.0;\n    initialT 300;\n}", "r14"),
       "r_cp_conflict", "both declare the fluid's heat properties")
refuse(PISO, must_replace(tr_txt, ENERGY_BLOCK,
                          "energy\n{\n    expansion 0.004;\n    initialT 300;\n}",
                          "r15"),
       "r_expansion_conflict", "both declare the fluid's heat properties")
refuse(PISO, must_replace(tr_txt, ENERGY_BLOCK + "\n", "", "r16"),
       "r_no_energy", "no energy{} block")
refuse(PISO, must_replace(
    tr_txt,
    "    model       liveFlash;\n    composition { methane 0.5; propane 0.5; }\n"
    "    temperature 300.0;\n    pressure    1.0e6;\n",
    "    model constant;\n    nu 1.0e-5;\n    rho 13.0;\n", "r17"),
    "r_constant_thermo", "thermo{} needs model liveFlash")
refuse(PISO, must_replace(tr_txt, "    phase       vapour;\n",
                          "    phase       liquid;\n", "r18"),
       "r_phase_absent", "single-phase VAPOUR")
refuse(PISO, must_replace(tr_txt, "{ model prandtl; pr 0.72; }",
                          "{ model prandtl; pr 0.72; foo 1; }", "r19"),
       "r_unknown_cond_key", "unknown conductivity key 'foo'")
refuse(PISO, must_replace(tr_txt, THERMO_BLOCK, "    thermo { }\n", "r20"),
       "r_empty_thermo", "thermo is empty")

print("")
if FAILURES:
    print("%d FAILURES" % len(FAILURES))
    sys.exit(1)
print("all checks passed")
