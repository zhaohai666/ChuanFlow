#!/usr/bin/env python3
"""5.482 (VARDEN): variable-density 3D momentum coupled to a real-gas EOS.

A `piso{ variableDensity yes; }` case hands its absolute pressure field [Pa]
to the properties provider's EOS hook at the start of every step
(`IDensityFromPressure::refreshDensity`), takes rho and mu = rho*nu from it,
and solves the mass-based low-Mach pair

    rho dU/dt + div(rho_f phi, U) - div(mu grad U) = -grad(p) + rho f
    (rho(p) - rho(pStart)) V/dt + div(rho_f phi) = 0

with the isothermal slope d(rho)/dp added as a diagonal storage term in the
pressure Poisson so the EOS density closes mass conservation.  p is absolute
Pa, phi stays volumetric, and the density is re-priced once per step (one EOS
lag).  All existing cases (no toggle) keep the kinematic step bit for bit.

What is verified, in order:

  A. EOS channel provenance (tests/cases/fvm3dVardenEos).  The steady methane
     vapour channel (40 cells, 4.0 -> 3.0 MPa, 300 K, liveFlash) prints the
     variable-density line with 400 updates and reports rho in 20.99 .. 27.65
     kg/m3 (real-gas, not constant).  Every cell's VTU rho, mu and the logged
     psi range match an independent PURE-PYTHON derivation (PR76 cubic with the
     published constants for single-phase vapour + Stiel-Thodos/Lohrenberg-
     Bray-Clark viscosity + central-difference density slope, no library call)
     at the cell's own pressure; the logged rho and p ranges equal the VTU
     ranges; mass flow rho*Ux*dy*dz is conserved across the channel columns;
     the transverse velocity stays tiny; worstContinuity is below 1e-5.

  B. One-step EOS lag.  A 4-step and a 5-step run of the same case: the 5-step
     rho and mu fields equal PR/LBC at the 4-step pressure field (to 1e-9
     relative) and visibly differ from PR/LBC at the 5-step pressure (so the
     lag is exact, not accidental agreement); the log reports updates 5 and
     moved 40.

  C. Constant-density twin.  `properties{ model constant; nu 5e-7; rho 32; }`
     with `variableDensity yes` and the absolute pressure scaled by rho must
     reproduce the kinematic twin (same force, p/32) bit for bit: max |dU| and
     the p/r scaling defect are at round-off; psi is 0, rho/mu are constant,
     the variable-density log reports model constant, and the kinematic twin
     (no toggle) carries no rho/mu arrays and no variable-density line while
     keeping the legacy `properties online:` line.

  D. Refusals.  Invalid toggle word, pRgh, missing properties, online no,
     totalPressure{} patch, pressureOutlet patch, axisymmetric wedge, dualTime,
     porous zone, rotatingFrame, backward ddt, non-positive initial p (two
     values), unseeded pressure for both EOS and constant providers, and a
     non-positive initial p on the kinematic path: all loud.

usage: check_varden_eos3d.py <piso-foam> <case.dict>
"""
import math
import os
import re
import subprocess
import sys
import tempfile
import xml.etree.ElementTree as ET

if len(sys.argv) != 3:
    raise SystemExit(__doc__)

PISO = os.path.abspath(sys.argv[1])
CASE = os.path.abspath(sys.argv[2])

NUM = r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?"
R = 8.314462618
SQRT2 = 1.4142135623730951
OMEGA_A = 0.45723552892138218
OMEGA_B = 0.07779607390388846
METHANE = dict(mw=16.043e-3, Tc=190.564, Pc=45.992e5, omega=0.0115,
               mw_g=16.043)

FAILURES = []


def fail(msg):
    FAILURES.append(msg)
    print("FAIL: %s" % msg)


def ok(msg):
    print("  ok: %s" % msg)


def rel(a, b):
    return abs(a - b) / max(abs(b), 1e-300)


def read(path):
    with open(path, encoding="utf-8") as fh:
        return fh.read()


def strip_comments(text):
    return re.sub(r"//[^\n]*", "", text)


def find_block(text, key):
    m = re.search(r"(?m)^[ \t]*" + re.escape(key) + r"\s*\{", text)
    if not m:
        raise RuntimeError("no %s{} block" % key)
    ob = m.end() - 1
    depth = 0
    i = ob
    while i < len(text):
        if text[i] == "{":
            depth += 1
        elif text[i] == "}":
            depth -= 1
            if depth == 0:
                return m.start(), ob, i
        i += 1
    raise RuntimeError("unbalanced %s{} block" % key)


def block_text(text, key):
    _, ob, cb = find_block(text, key)
    return text[ob:cb + 1]


def remove_block(text, key):
    s, ob, cb = find_block(text, key)
    return text[:s] + text[cb + 1:]


def replace_block(text, key, new):
    s, ob, cb = find_block(text, key)
    return text[:s] + new + text[cb + 1:]


def insert_block_end(text, key, add):
    _, ob, cb = find_block(text, key)
    return text[:cb] + add + text[cb:]


def must_replace(text, old, new, tag):
    if old not in text:
        raise RuntimeError("mutation %s: pattern not found: %r" % (tag, old))
    return text.replace(old, new, 1)


TMP = tempfile.mkdtemp(prefix="chflow-varden-eos-")


def set_output(text, tag):
    new, count = re.subn(r"vtk\s+\S+\.vtu;", "vtk %s.vtu;" % tag, text)
    if count != 1:
        raise RuntimeError("output mutation %s: found %d vtk lines" % (tag, count))
    return new


def run_raw(text, tag):
    path = os.path.join(TMP, tag + ".dict")
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(text)
    p = subprocess.run([PISO, path], capture_output=True, text=True, cwd=TMP)
    return (p.stdout or "") + (p.stderr or ""), p.returncode


def run_case(text, tag):
    blob, rc = run_raw(text, tag)
    if rc != 0:
        fail("%s: run exited %d\n%s" % (tag, rc, blob[-1500:]))
        return blob, None
    return blob, os.path.join(TMP, tag + ".vtu")


def refuse(text, tag, needle):
    blob, rc = run_raw(text, tag)
    if rc == 0:
        fail("refusal %s: run succeeded instead of refusing" % tag)
    elif needle not in blob:
        fail("refusal %s: expected %r in\n%s" % (tag, needle, blob[-1000:]))
    else:
        ok("refused %s" % tag)


# ------------------------------------------------------- independent PR/LBC --
# Peng-Robinson 1976 cubic (published constants, single-phase vapour root) and
# the Lohrenz-Bray-Clark 1964 residual viscosity with Stiel-Thodos dilute gas.
# No call into chflow-pvt or cf_pvt.
def pr76_kappa(w):
    return 0.37464 + 1.54226 * w - 0.26992 * w * w


def cubic_real_roots(c2, c1, c0):
    p = c1 - c2 * c2 / 3.0
    q = 2.0 * c2 ** 3 / 27.0 - c2 * c1 / 3.0 + c0
    disc = q * q / 4.0 + p ** 3 / 27.0
    shift = -c2 / 3.0
    if disc > 0.0:
        s = math.sqrt(disc)
        return [math.cbrt(-q / 2.0 + s) + math.cbrt(-q / 2.0 - s) + shift]
    if p >= 0.0:
        return [shift]
    r = math.sqrt(-p ** 3 / 27.0)
    m = 2.0 * math.sqrt(-p / 3.0)
    th = math.acos(max(-1.0, min(1.0, -q / (2.0 * r))))
    return sorted(m * math.cos((th + 2.0 * k * math.pi) / 3.0) + shift
                  for k in range(3))


def pr_vapour(T, p):
    c = METHANE
    k = pr76_kappa(c["omega"])
    alpha = (1.0 + k * (1.0 - math.sqrt(T / c["Tc"]))) ** 2
    rtc = R * c["Tc"]
    a = OMEGA_A * rtc * rtc / c["Pc"] * alpha
    b = OMEGA_B * rtc / c["Pc"]
    A = a * p / (R * T) ** 2
    B = b * p / (R * T)
    roots = [z for z in cubic_real_roots(-(1.0 - B),
                                         A - 3.0 * B * B - 2.0 * B,
                                         -(A * B - B * B - B ** 3))
             if z > B * (1.0 + 1e-12)]
    if not roots:
        raise RuntimeError("PR cubic has no vapour root at T=%g p=%g" % (T, p))
    Z = max(roots)
    Vm = Z * R * T / p
    rho = p * c["mw"] / (Z * R * T)
    return rho, Vm


def stiel_thodos(T, Tc, Pc, MWg):
    Tr = T / Tc
    pcAtm = Pc / 101325.0
    xi = Tc ** (1.0 / 6.0) / (math.sqrt(MWg) * pcAtm ** (2.0 / 3.0))
    if Tr > 1.5:
        return 17.78e-5 * (4.58 * Tr - 1.67) ** 0.625 / xi
    return 34.0e-5 * Tr ** 0.94 / xi


def lbc_mu(T, Vm):
    c = METHANE
    Vc = 0.3074 * R * c["Tc"] / c["Pc"]
    rr = Vc / Vm
    mu0 = stiel_thodos(T, c["Tc"], c["Pc"], c["mw_g"])
    pcAtm = c["Pc"] / 101325.0
    xi = c["Tc"] ** (1.0 / 6.0) / (math.sqrt(c["mw_g"])
                                   * pcAtm ** (2.0 / 3.0))
    poly = (0.1023 + 0.023364 * rr + 0.058533 * rr * rr
            - 0.040758 * rr ** 3 + 0.0093324 * rr ** 4)
    return (mu0 + (poly ** 4 - 1.0e-4) / xi) * 1.0e-3


def pr_eos(T, p):
    rho, Vm = pr_vapour(T, p)
    return rho, lbc_mu(T, Vm)


def pr_psi(T, p):
    dp = max(1.0, abs(p)) * 1.0e-6
    return (pr_vapour(T, p + dp)[0] - pr_vapour(T, p - dp)[0]) / (2.0 * dp)


# --------------------------------------------------------------- VTU parse --
def parse_vtu(path):
    root = ET.parse(path).getroot()
    piece = root.find(".//Piece")
    pts = [tuple(map(float, line.split()))
           for line in piece.find(".//Points/DataArray").text.splitlines()
           if line.strip()]
    conn = [int(v) for v in
            piece.find('.//Cells/DataArray[@Name="connectivity"]').text.split()]
    offs = [int(v) for v in
            piece.find('.//Cells/DataArray[@Name="offsets"]').text.split()]
    data = {}
    for da in piece.findall("CellData/DataArray"):
        nm = da.attrib["Name"]
        ncomp = int(da.attrib.get("NumberOfComponents", "1"))
        vals = [float(v) for v in da.text.split()]
        if ncomp == 1:
            data[nm] = vals
        else:
            data[nm] = [vals[i * ncomp:(i + 1) * ncomp]
                        for i in range(len(vals) // ncomp)]
    cells = []
    s = 0
    for c in range(len(offs)):
        ids = conn[s:offs[c]]
        s = offs[c]
        xs = [pts[i][0] for i in ids]
        ys = [pts[i][1] for i in ids]
        zs = [pts[i][2] for i in ids]
        dx = max(xs) - min(xs)
        dy = max(ys) - min(ys)
        dz = max(zs) - min(zs)
        cells.append(dict(cx=sum(xs) / len(xs), cy=sum(ys) / len(ys),
                          dy=dy, dz=dz, vol=dx * dy * dz))
    return dict(n=len(offs), cells=cells, fields=data)


# -------------------------------------------------------------- log parse ---
ON_RE = re.compile(
    r"piso: variable-density momentum on \(provider '([^']+)', density"
    r" model '([^']+)'\)")
VD_RE = re.compile(
    r"variable density: model (\S+) updates (\d+) moved (\d+) rho (" + NUM
    + r") \.\. (" + NUM + r") \[kg/m3\] p (" + NUM + r") \.\. (" + NUM
    + r") \[Pa\] psi (" + NUM + r") \.\. (" + NUM + r") \[kg/\(m3 Pa\)\]")
DONE_RE = re.compile(
    r"piso done: steps (\d+) endTime (" + NUM + r") maxCorrectors (\d+)"
    r" worstContinuity (" + NUM + r")")


def parse_vd(blob):
    m = VD_RE.search(blob)
    if not m:
        return None
    return dict(model=m.group(1), updates=int(m.group(2)),
                moved=int(m.group(3)), rho_lo=float(m.group(4)),
                rho_hi=float(m.group(5)), p_lo=float(m.group(6)),
                p_hi=float(m.group(7)), psi_lo=float(m.group(8)),
                psi_hi=float(m.group(9)))


def parse_done(blob):
    m = DONE_RE.search(blob)
    if not m:
        return None
    return dict(steps=int(m.group(1)), endTime=float(m.group(2)),
                maxCorrectors=int(m.group(3)),
                worstContinuity=float(m.group(4)))


# =================================================================== A =====
base = read(CASE)

print("A. EOS channel provenance (methane vapour, 40 cells, 4.0 -> 3.0 MPa)")
blob, vtu_path = run_case(set_output(base, "steady"), "steady")
if vtu_path is None:
    print("FAIL: steady EOS run did not produce a VTU")
    sys.exit(1)
m = ON_RE.search(blob)
if not m:
    fail("steady: no variable-density on line")
elif m.group(1) != "liveFlashVapour" or m.group(2) != "liveFlashEos":
    fail("steady: on line provider/model %r/%r" % (m.group(1), m.group(2)))
else:
    ok("on line provider '%s' density model '%s'"
       % (m.group(1), m.group(2)))

if "initial p = 3.5e+06 Pa" not in blob:
    fail("steady: missing initial p seed line")
else:
    ok("initial p seeded at 3.5e6 Pa")

vd = parse_vd(blob)
done = parse_done(blob)
if vd is None:
    fail("steady: no variable density log line")
if done is None:
    fail("steady: no piso done line")

if "properties online:" in blob:
    fail("steady: legacy properties online line still printed")
else:
    ok("legacy properties online line suppressed in variable-density mode")
if "p dynamic range" in blob:
    fail("steady: kinematic p dynamic range line printed (p is Pa now)")
else:
    ok("kinematic p dynamic range line absent")
if "properties: model liveFlashVapour" not in blob:
    fail("steady: properties reading line missing")
else:
    ok("properties reading line present")

vtu = parse_vtu(vtu_path)
for need in ("p", "rho", "mu", "U"):
    if need not in vtu["fields"]:
        fail("steady: VTU field %s missing" % need)
if vtu["n"] != 40:
    fail("steady: expected 40 cells, got %d" % vtu["n"])
p = vtu["fields"]["p"]
rho = vtu["fields"]["rho"]
mu = vtu["fields"]["mu"]
U = vtu["fields"]["U"]
T = 300.0

if not all(v > 0.0 for v in p):
    fail("steady: non-positive absolute pressure in VTU")
else:
    ok("p is absolute positive Pa: %.1f .. %.1f" % (min(p), max(p)))

err_rho = max(rel(rho[c], pr_eos(T, p[c])[0]) for c in range(vtu["n"]))
err_mu = max(rel(mu[c], pr_eos(T, p[c])[1]) for c in range(vtu["n"]))
if err_rho > 1e-9:
    fail("steady: rho vs independent PR rel %.3e" % err_rho)
else:
    ok("VTU rho vs independent PR76 at cell p: max rel %.3e" % err_rho)
if err_mu > 1e-9:
    fail("steady: mu vs independent LBC rel %.3e" % err_mu)
else:
    ok("VTU mu vs independent LBC at cell p: max rel %.3e" % err_mu)

if vd is not None:
    if (vd["model"] != "liveFlashEos" or vd["updates"] != 400
            or vd["moved"] != 0):
        fail("steady: vd line model/updates/moved = %s/%d/%d"
             % (vd["model"], vd["updates"], vd["moved"]))
    else:
        ok("vd line: model liveFlashEos updates 400 moved 0")
    if rel(vd["rho_lo"], min(rho)) > 1e-9 or rel(vd["rho_hi"], max(rho)) > 1e-9:
        fail("steady: log rho range %.12g..%.12g vs VTU %.12g..%.12g"
             % (vd["rho_lo"], vd["rho_hi"], min(rho), max(rho)))
    else:
        ok("log rho range matches VTU (%.6g .. %.6g kg/m3)"
           % (min(rho), max(rho)))
    if rel(vd["p_lo"], min(p)) > 1e-9 or rel(vd["p_hi"], max(p)) > 1e-9:
        fail("steady: log p range %.12g..%.12g vs VTU %.12g..%.12g"
             % (vd["p_lo"], vd["p_hi"], min(p), max(p)))
    else:
        ok("log p range matches VTU (%.1f .. %.1f Pa)" % (min(p), max(p)))
    psi_ind = [pr_psi(T, p[c]) for c in range(vtu["n"])]
    d_lo = rel(vd["psi_lo"], min(psi_ind))
    d_hi = rel(vd["psi_hi"], max(psi_ind))
    if d_lo > 1e-6 or d_hi > 1e-6:
        fail("steady: log psi range %.12g..%.12g vs independent %.12g..%.12g"
             % (vd["psi_lo"], vd["psi_hi"], min(psi_ind), max(psi_ind)))
    else:
        ok("log psi range vs independent d(rho)/dp at cell p: rel %.3e/%.3e"
           % (d_lo, d_hi))

rho_decl = pr_eos(T, 3.5e6)[0]
if not (min(rho) < rho_decl < max(rho)) or max(rho) / min(rho) < 1.25:
    fail("steady: rho field not variable around %.6g: %.6g..%.6g"
         % (rho_decl, min(rho), max(rho)))
else:
    ok("density varies %.3fx around the declared %.6g kg/m3"
       % (max(rho) / min(rho), rho_decl))

cols = {}
for c in range(vtu["n"]):
    key = round(vtu["cells"][c]["cx"], 9)
    cols.setdefault(key, []).append(c)
mf = []
for x in sorted(cols):
    tot = 0.0
    for c in cols[x]:
        tot += rho[c] * U[c][0] * vtu["cells"][c]["dy"] * vtu["cells"][c]["dz"]
    mf.append(tot)
med = sorted(mf)[len(mf) // 2]
spread = (max(mf) - min(mf)) / abs(med)
if any(v <= 0.0 for v in mf):
    fail("steady: some column carries non-positive mass flow: %r" % mf)
elif spread > 5.0e-3:
    fail("steady: mass-flow spread across x columns %.4e > 5e-3 (mf %r)"
         % (spread, mf))
else:
    ok("mass flow per x column conserved: spread %.4e (median %.6e kg/s)"
       % (spread, med))

uy = max(abs(U[c][1]) for c in range(vtu["n"]))
if uy > 1e-4:
    fail("steady: transverse velocity %.3e > 1e-4 (fine-mesh PISO dt limit?)" % uy)
else:
    ok("transverse velocity max %.3e m/s" % uy)

if done is None:
    pass
elif done["steps"] != 400 or done["worstContinuity"] >= 1e-5:
    fail("steady: done line steps %d worstContinuity %.3e"
         % (done["steps"], done["worstContinuity"]))
else:
    ok("done: steps 400 worstContinuity %.6e < 1e-5"
       % done["worstContinuity"])

# =================================================================== B =====
print("B. One-step EOS lag (4-step vs 5-step run)")
txt4 = set_output(must_replace(base, "endTime       2.0e-4;",
                               "endTime       2.0e-6;", "lag4"), "lag4")
txt5 = set_output(must_replace(base, "endTime       2.0e-4;",
                               "endTime       2.5e-6;", "lag5"), "lag5")
blob4, p4_path = run_case(txt4, "lag4")
blob5, p5_path = run_case(txt5, "lag5")
if p4_path and p5_path:
    v4 = parse_vtu(p4_path)
    v5 = parse_vtu(p5_path)
    vd5 = parse_vd(blob5)
    if vd5 is None:
        fail("lag: no vd line on 5-step run")
    elif vd5["updates"] != 5 or vd5["moved"] != 40:
        fail("lag: expected updates 5 moved 40, got %d/%d"
             % (vd5["updates"], vd5["moved"]))
    else:
        ok("5-step run reports updates 5 moved 40")
    dp = max(abs(v5["fields"]["p"][c] - v4["fields"]["p"][c])
             for c in range(v5["n"]))
    if dp < 1.0:
        fail("lag: pressure did not move between step 4 and 5 (%.3e Pa)" % dp)
    else:
        ok("pressure moved %.1f Pa between step 4 and 5" % dp)
    e_lag = 0.0
    e_mu = 0.0
    e_vis = 0.0
    for c in range(v5["n"]):
        pr4, mu4 = pr_eos(300.0, v4["fields"]["p"][c])
        pr5 = pr_eos(300.0, v5["fields"]["p"][c])[0]
        e_lag = max(e_lag, rel(v5["fields"]["rho"][c], pr4))
        e_mu = max(e_mu, rel(v5["fields"]["mu"][c], mu4))
        e_vis = max(e_vis, rel(v5["fields"]["rho"][c], pr5))
    if e_lag > 1e-9 or e_mu > 1e-9:
        fail("lag: 5-step rho/mu vs PR/LBC at step-4 p: rel %.3e/%.3e"
             % (e_lag, e_mu))
    else:
        ok("rho/mu equal PR/LBC at the previous step's p: rel %.3e/%.3e"
           % (e_lag, e_mu))
    if e_vis < 1e-5:
        fail("lag: 5-step rho also matches PR at step-5 p (%.3e) -- lag not"
             " visible, check vacuous" % e_vis)
    else:
        ok("one-step lag visible: rho differs from PR(step-5 p) by %.3e" % e_vis)

# =================================================================== C =====
print("C. Constant-density twin vs kinematic twin")
const_props = ("properties\n{\n    model constant;\n    nu    5.0e-7;\n"
               "    rho   32.0;\n}\n")
cbase = replace_block(base, "properties", const_props)
cbase = set_output(must_replace(cbase, "endTime       2.0e-4;",
                                "endTime       5.0e-6;", "twin"), "const_vd")
cbase = insert_block_end(cbase, "piso", "    force (0.5 0 0);\n")

vd_const = cbase
kin = must_replace(cbase, "    variableDensity yes;\n", "", "twin-drop")
rho_c = 32.0
kin = replace_block(kin, "initial",
                    "initial { p %s; }\n" % ("%.17g" % (3.5e6 / rho_c)))
kin = must_replace(kin, "p 4.0e6;", "p %s;" % ("%.17g" % (4.0e6 / rho_c)),
                   "twin-left")
kin = must_replace(kin, "p 3.0e6;", "p %s;" % ("%.17g" % (3.0e6 / rho_c)),
                   "twin-right")
kin = set_output(kin, "kin_twin")

blob_c, vc_path = run_case(vd_const, "const_vd")
blob_k, vk_path = run_case(kin, "kin_twin")
if vc_path and vk_path:
    vc = parse_vtu(vc_path)
    vk = parse_vtu(vk_path)
    vdc = parse_vd(blob_c)
    if vdc is None:
        fail("const twin: no variable density line")
    else:
        if (vdc["model"] != "constant" or vdc["updates"] != 10
                or vdc["moved"] != 0):
            fail("const twin: vd line model/updates/moved = %s/%d/%d"
                 % (vdc["model"], vdc["updates"], vdc["moved"]))
        if (abs(vdc["rho_lo"] - rho_c) > 1e-12
                or abs(vdc["rho_hi"] - rho_c) > 1e-12):
            fail("const twin: rho range %.12g..%.12g != 32"
                 % (vdc["rho_lo"], vdc["rho_hi"]))
        if abs(vdc["psi_lo"]) > 0.0 or abs(vdc["psi_hi"]) > 0.0:
            fail("const twin: psi range %.3e..%.3e != 0"
                 % (vdc["psi_lo"], vdc["psi_hi"]))
        if (vdc["model"] == "constant" and vdc["rho_lo"] == rho_c
                and vdc["rho_hi"] == rho_c and vdc["psi_lo"] == 0.0
                and vdc["psi_hi"] == 0.0):
            ok("const twin vd line: model constant updates 10 rho 32 .. 32"
               " psi 0 .. 0")
    if "properties online:" in blob_c:
        fail("const twin: varDen still prints legacy properties online line")
    if "properties online:" not in blob_k:
        fail("kinematic twin: legacy properties online line missing")
    if "rho" in vc["fields"] and "mu" in vc["fields"]:
        if (any(r != rho_c for r in vc["fields"]["rho"])
                or any(rel(m, 1.6e-5) > 1e-12 for m in vc["fields"]["mu"])):
            fail("const twin: VTU rho/mu not the constant 32/1.6e-5")
        else:
            ok("const twin VTU carries constant rho 32, mu 1.6e-5")
    else:
        fail("const twin: VTU rho/mu arrays missing")
    if "rho" in vk["fields"] or "mu" in vk["fields"]:
        fail("kinematic twin: VTU carries rho/mu arrays it should not")
    else:
        ok("kinematic twin VTU has no rho/mu arrays")

    dU = max(max(abs(vc["fields"]["U"][c][k] - vk["fields"]["U"][c][k])
                 for k in range(3)) for c in range(vc["n"]))
    scale = max(abs(v) for v in vc["fields"]["p"])
    dp = max(abs(vc["fields"]["p"][c]
                 - rho_c * vk["fields"]["p"][c]) for c in range(vc["n"]))
    if dU > 1e-12:
        fail("const twin: max |dU| vs kinematic twin %.3e" % dU)
    else:
        ok("const twin U identical to kinematic twin: max |dU| %.3e" % dU)
    if dp / scale > 1e-10:
        fail("const twin: max |dp|/scale = %.3e (p_vd != rho p_kin)"
             % (dp / scale))
    else:
        ok("const twin p_vd == rho*p_kin: max rel %.3e" % (dp / scale))

# =================================================================== D =====
print("D. Refusals")
refuse(must_replace(base, "variableDensity yes;", "variableDensity maybe;",
                    "bad-word"), "badword",
       "variableDensity must be yes or no, got 'maybe'")
refuse(insert_block_end(base, "piso", "    pRgh true;\n"), "prgh",
       "variableDensity needs the full absolute pressure")
refuse(remove_block(base, "properties") + "\nnu 0.01;\n", "noprops",
       "variableDensity needs a properties{} provider")
refuse(insert_block_end(base, "properties", "    online no;\n"), "offline",
       "properties must stay online")
refuse(must_replace(base,
                    "right { UType zeroGradient; p 3.0e6; pType fixedValue; }",
                    "right { UType zeroGradient; p 3.0e6; pType fixedValue;"
                    " totalPressure { p0 3.0e6; direction (1 0 0); } }",
                    "tp"), "totalpressure",
       "does not carry totalPressure{} on patch 'right'")
tp_out = must_replace(base, "xmax  { name right;  type patch; }",
                      "xmax  { name right;  type pressureOutlet; }", "po-t")
tp_out = must_replace(tp_out,
                      "right { UType zeroGradient; p 3.0e6; pType fixedValue; }",
                      "right { p 3.0e6; }", "po-p")
refuse(tp_out, "pressureoutlet",
       "does not carry the pressureOutlet patch 'right'")
refuse(base + "\naxisymmetric\n{\n    on true;\n    origin (0 0 0);\n"
       "    axis (0 0 1);\n}\n", "wedge",
       "does not carry the axisymmetric wedge source")
refuse(insert_block_end(base, "piso",
                        "    dualTime { innerTol 1e-9; maxInner 20; cfl 10.0;"
                        " localTimeScale false; }\n"), "dualtime",
       "does not carry dualTime")
refuse(base + "\nporous\n{\n    screen\n    {\n        box (0.004 0 0"
       " 0.006 4.0e-6 1.0e-6);\n        inertialResistance 20;\n    }\n}\n",
       "porous", "does not carry porous zones")
refuse(base + "\nrotatingFrame\n{\n    rotor\n    {\n        box (0.004 0 0"
       " 0.006 4.0e-6 1.0e-6);\n        origin (0 0 0);\n"
       "        axis (0 0 1);\n        omega 1.0;\n    }\n}\n",
       "rotating", "does not carry porous zones, the rotating frame")
refuse(must_replace(base, "ddt       Euler;", "ddt       backward;",
                    "backward"), "backward",
       "implemented for the Euler ddt only (got 'backward')")
refuse(must_replace(base, "initial { p 3.5e6; }", "initial { p 0; }", "p0"),
       "initzero", "initial: p must be a positive absolute pressure in Pa")
refuse(must_replace(base, "initial { p 3.5e6; }", "initial { p -3.5e6; }",
                    "pneg"), "initneg",
       "initial: p must be a positive absolute pressure in Pa")
refuse(remove_block(base, "initial"), "noinit-eos",
       "variable-density EOS needs an absolute positive pressure [Pa]")
refuse(remove_block(cbase.replace("    force (0.5 0 0);\n", ""), "initial"),
       "noinit-const",
       "variable-density momentum needs a positive absolute pressure [Pa]"
       " at every cell")
refuse(must_replace(kin, "initial { p %s; }" % ("%.17g" % (3.5e6 / rho_c)),
                    "initial { p -1; }", "kin-neg"), "kininitneg",
       "initial: p must be a positive absolute pressure in Pa")

if FAILURES:
    print("\n%d FAILURE(S)" % len(FAILURES))
    for f in FAILURES:
        print("  - " + f)
    sys.exit(1)
print("\nall checks passed")
