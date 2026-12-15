#!/usr/bin/env python3
"""5.471 (PVT): independent verification of the temperature-dependent binary
interaction parameters (Mixture::setBinaryInteractionSlope /
binaryInteractionAt, consumed by pengRobinson.cpp and srk.cpp
mixtureParameters at the mixture temperature).

Published forms (>= 2 independent sources, recorded in Components.h):
  * linear arm kij(T) = k0 + kT (T - 273.15): Privat & Jaubert, Fluid Phase
    Equilibria 567 (2023) 113697, Eq. (33) (Stryjek, open access); the same
    linear-in-T term is the D*T arm of the DECHEMA/Knapp (1982) kij(T)
    polynomial tabulated per pair in EN ISO 18453:2005.
  * constant arm from the Chueh-Prausnitz 1-2 construction,
    kij = 1 - [2 (Vc_i Vc_j)^{1/6} / (Vc_i^{1/3} + Vc_j^{1/3})]^3:
    Privat & Jaubert Eq. (28) + the independent restatement of the 1967 rule
    (pseudo-critical cross volume (1/8)(Vc_i^{1/3}+Vc_j^{1/3})^3 with
    Tc_ij = sqrt(Tc_i Tc_j)(1-kij)) in arXiv:2408.05947v1, Eq. (11)-(15).

Judgements:
  * per-pair echo k0 / kT / kijT re-derived at 1e-12, including the closed
    Chueh-Prausnitz k0 from the declared critical compressibilities;
  * independent PR phase check (density, Z, molar mass, fugacity equality)
    at the evaluated kij(T) for every flash, at three temperatures;
  * GOLDEN: identical critical volumes give kij == 0.0 EXACTLY (Python);
  * GOLDEN: kT == 0 twin is bitwise the constant-kij twin built from the
    historical `binaryInteraction {}` block with the same k0 values;
  * directionality: kij(T) strictly decreasing for kT < 0 across T, and the
    flash report differs between the T and the kT=0 twin;
  * loud rejections: self-pair, unknown method, unknown pair key, both k0 and
    method, pair name outside the composition, chuehPrausnitz without a
    declared criticalCompressibility;
  * gated twin: stripping the block leaves the report byte-identical.

usage: check_pvt_bic_t.py <pvtExe> <caseDict>
"""
import math
import os
import re
import subprocess
import sys

if len(sys.argv) != 3:
    raise SystemExit(__doc__)

exe, case = sys.argv[1], sys.argv[2]
src = open(case).read()

R = 8.314462618
SQRT2 = 1.4142135623730951
OMEGA_A = 0.45723552892138218
OMEGA_B = 0.07779607390388846

# Independent PR76 kappa (Cantera 3.1 docs, PR76 original coefficients).
def pr76_kappa(w):
    return 0.37464 + 1.54226 * w - 0.26992 * w * w


fails = []
NCHECK = [0]


def check(name, cond, detail=""):
    NCHECK[0] += 1
    print(f"{'ok:  ' if cond else 'FAIL:'} {name} {detail}")
    if not cond:
        fails.append(name)


def run(path):
    r = subprocess.run([exe, path], capture_output=True, text=True)
    return r.returncode, r.stdout + r.stderr


# ---- parse composition (built-ins + custom blocks) --------------------------
CT = {
    "methane": (16.043, 190.564, 45.992e5, 0.0115, None),
}
comp = re.search(r"^composition\s*\{(.*?)^\}", src, re.S | re.M).group(1)
feed, props = {}, {}
for m in re.finditer(r"([A-Za-z_]\w*)\s*\{([^}]*)\}", comp):
    nm, body = m.group(1), m.group(2)
    g = lambda k: float(re.search(r"\b" + k + r"\s+([-+0-9.eE]+)\s*;", body).group(1))
    feed[nm] = g("fraction")
    props[nm] = (g("molarMass") * 1e3, g("Tc"), g("Pc"), g("omega"),
                 g("criticalCompressibility"))
for nm, v in re.findall(r"([A-Za-z_]\w*)\s+([-+0-9.eE]+)\s*;",
                        re.sub(r"[A-Za-z_]\w*\s*\{[^}]*\}", "", comp)):
    feed[nm] = float(v)
    props[nm] = CT[nm]
tot = sum(feed.values())
feed = {k: v / tot for k, v in feed.items()}
ORDER = list(feed)

temperature = float(re.search(r"temperature\s+([-+0-9.eE]+)\s*;", src).group(1))

# ---- parse binaryInteractionT pairs ----------------------------------------
pairs = {}
bt = re.search(r"^binaryInteractionT\s*\{(.*?)^\}", src, re.S | re.M).group(1)
_pos = 0
while True:
    mo = re.search(r"([A-Za-z_]\w*)\s*\{", bt[_pos:])
    if not mo:
        break
    ni = mo.group(1)
    j = _pos + mo.end() - 1
    depth, k = 0, j
    while k < len(bt):
        if bt[k] == "{":
            depth += 1
        elif bt[k] == "}":
            depth -= 1
            if depth == 0:
                break
        k += 1
    inner = bt[j + 1:k]
    for mj in re.finditer(r"([A-Za-z_]\w*)\s*\{([^}]*)\}", inner):
        nj, pd = mj.group(1), mj.group(2)
        k0 = re.search(r"\bk0\s+([-+0-9.eE]+)\s*;", pd)
        kT = re.search(r"\bkT\s+([-+0-9.eE]+)\s*;", pd)
        method = "chuehPrausnitz" if "chuehPrausnitz" in pd else None
        pairs[(ni, nj)] = (float(k0.group(1)) if k0 else None,
                           float(kT.group(1)) if kT else 0.0, method)
    _pos = k + 1


def cp_kij(a, b):
    va = props[a][4] * R * props[a][1] / props[a][2]
    vb = props[b][4] * R * props[b][1] / props[b][2]
    r = 2.0 * math.sqrt(va * vb) ** (1.0 / 3.0) / (va ** (1.0 / 3.0) + vb ** (1.0 / 3.0))
    return 1.0 - r ** 3


def kij_at(a, b, T):
    if a == b:
        return 0.0
    key = (a, b) if (a, b) in pairs else ((b, a) if (b, a) in pairs else None)
    if key is None:
        return 0.0
    k0, kT, method = pairs[key]
    k0 = cp_kij(*key) if method else (k0 or 0.0)
    return k0 + kT * (T - 273.15)


# ---- independent PR phase solve ---------------------------------------------
def cbrt(x):
    return math.copysign(abs(x) ** (1.0 / 3.0), x)


def cubic_real_roots(c2, c1, c0):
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


def pr_phase(names, zs, T, p, pref):
    n = len(names)
    MWl = [props[c][0] * 1e-3 for c in names]
    M = sum(z * m for z, m in zip(zs, MWl))
    RT = R * T
    aI, bI = [], []
    for c in names:
        _, Tc, Pc, w, _ = props[c]
        alpha = (1.0 + pr76_kappa(w) * (1.0 - math.sqrt(T / Tc))) ** 2
        aI.append(OMEGA_A * (R * Tc) ** 2 / Pc * alpha)
        bI.append(OMEGA_B * R * Tc / Pc)
    aIJ = [[math.sqrt(aI[i] * aI[j]) * (1.0 - kij_at(names[i], names[j], T))
            for j in range(n)] for i in range(n)]
    bMix = sum(zs[i] * bI[i] for i in range(n))
    aMix = sum(zs[i] * zs[j] * aIJ[i][j] for i in range(n) for j in range(n))
    A = aMix * p / (RT * RT)
    B = bMix * p / RT
    roots = [z for z in cubic_real_roots(-(1.0 - B), A - 3.0 * B * B - 2.0 * B,
                                         -(A * B - B * B - B ** 3))
             if z > B * (1.0 + 1e-12)]
    if not roots:
        raise SystemExit("PR cubic has no physical root")

    def lnphi(Z):
        lt = math.log((Z + (1.0 + SQRT2) * B) / (Z + (1.0 - SQRT2) * B))
        out = []
        for i in range(n):
            sA = sum(zs[j] * aIJ[i][j] for j in range(n))
            biB = bI[i] / bMix
            out.append(biB * (Z - 1.0) - math.log(Z - B)
                       - A / (2.0 * SQRT2 * B) * (2.0 * sA / aMix - biB) * lt)
        return out

    distinct = sorted(set(roots))
    Z = distinct[0] if pref == "liquid" else distinct[-1]
    return Z, Z * RT / p, M, lnphi(Z)


def parse(out):
    flashes, cur = [], None
    for line in out.splitlines():
        t = line.replace("[chflow]", "").split()
        if not t or t[0] != "pvt":
            continue
        k = t[1]
        if k == "flash":
            kv = dict(zip(t[2::2], t[3::2]))
            cur = {"T": float(kv["T"]), "p": float(kv["p"]),
                   "beta": float(kv["beta"]), "single": kv["single"] == "1",
                   "converged": kv["converged"] == "1",
                   "residual": float(kv["residual"]), "x": {}, "y": {}}
            flashes.append(cur)
        elif k == "liquid" and cur is not None:
            cur["rhoL"], cur["ML"] = float(t[3]), float(t[5])
        elif k == "vapour" and cur is not None:
            cur["rhoV"], cur["MV"] = float(t[3]), float(t[5])
        elif k in ("x", "y") and cur is not None:
            cur[k][t[2]] = float(t[3])
    return flashes


def verify_flash(f, tag):
    T = f["T"]
    check(f"{tag} converged", f["converged"], "stalled")
    check(f"{tag} residual (1e-9)", f["residual"] < 1e-9, f"{f['residual']:.3g}")
    for c in ORDER:
        got = f["beta"] * f["y"][c] + (1.0 - f["beta"]) * f["x"][c]
        check(f"{tag} material balance {c}",
              abs(got - feed[c]) <= 1e-8 + 1e-8 * feed[c], f"{got} vs {feed[c]}")
    for side, rho, Mrep, pref in (("x", "rhoL", "ML", "liquid"),
                                  ("y", "rhoV", "MV", "vapour")):
        names = list(f[side])
        zs = [f[side][c] for c in names]
        Z, Vm, M, lp = pr_phase(names, zs, T, f["p"], pref)
        check(f"{tag} {side} molar mass (1e-9)",
              abs(f[Mrep] - M) <= 1e-9 * M, f"{f[Mrep]!r} vs {M!r}")
        check(f"{tag} {side} density (1e-9)",
              abs(f[rho] - M / Vm) <= 1e-9 * (M / Vm) + 1e-6)
    lpL = pr_phase(list(f["x"]), [f["x"][c] for c in f["x"]], T, f["p"], "liquid")[3]
    lpV = pr_phase(list(f["y"]), [f["y"][c] for c in f["y"]], T, f["p"], "vapour")[3]
    for i, c in enumerate(f["x"]):
        lnK = lpL[i] - lpV[i]
        check(f"{tag} fugacity equality {c}",
              abs(lnK - math.log(f["y"][c] / f["x"][c])) < 1e-7,
              f"{lnK:.8g} vs {math.log(f['y'][c]/f['x'][c]):.8g}")


# ---- main run ---------------------------------------------------------------
rc, out = run(case)
check("app ran", rc == 0, out[-200:] if rc else "")
flashes = parse(out)
check("three flashes", len(flashes) == 3, f"{len(flashes)}")
for f in flashes:
    verify_flash(f, f"p={f['p']:.4g}")

# ---- per-pair echo re-derivation (1e-12) ------------------------------------
for (ni, nj), (k0d, kT, method) in pairs.items():
    m = re.search(r"pvt binaryInteractionT pair " + ni + " " + nj +
                  r" k0 ([-+0-9.eE]+) kT ([-+0-9.eE]+) T ([-+0-9.eE]+)"
                  r" kijT ([-+0-9.eE]+)", out)
    check(f"pair {ni}/{nj} echoed", m is not None)
    if not m:
        continue
    k0 = float(m.group(1))
    want0 = cp_kij(ni, nj) if method else (k0d or 0.0)
    check(f"pair {ni}/{nj} k0 == {'Chueh-Prausnitz' if method else 'declared'}"
          " (1e-12)", abs(k0 - want0) <= 1e-12 * max(1.0, abs(want0)),
          f"{k0!r} vs {want0!r}")
    check(f"pair {ni}/{nj} kT echoed", float(m.group(2)) == kT)
    check(f"pair {ni}/{nj} kijT == k0 + kT (T-273.15) (1e-12)",
          abs(float(m.group(4)) - (k0 + kT * (temperature - 273.15)))
          <= 1e-12 * max(1.0, abs(k0)))

# ---- GOLDEN: identical critical volumes -> kij == 0 EXACTLY -----------------
check("C-P identical Vc gives kij == 0.0 bitwise", cp_kij("c1x", "c1x") == 0.0,
      repr(cp_kij("c1x", "c1x")))

# ---- multi-temperature rewrites ---------------------------------------------
for T2 in (250.0, 350.0):
    vsrc = src.replace("temperature 300.0;", f"temperature {T2};")
    path = f"/tmp/_cf_bict_T{int(T2)}.dict"
    with open(path, "w") as fh:
        fh.write(vsrc)
    rc2, out2 = run(path)
    check(f"T={T2} ran", rc2 == 0)
    for (ni, nj), (k0d, kT, method) in pairs.items():
        m = re.search(r"pvt binaryInteractionT pair " + ni + " " + nj +
                      r" k0 [-+0-9.eE]+ kT [-+0-9.eE]+ T ([-+0-9.eE]+)"
                      r" kijT ([-+0-9.eE]+)", out2)
        check(f"T={T2} pair {ni}/{nj} echoed", m is not None)
        if not m:
            continue
        k0v = re.search(r"pvt binaryInteractionT pair " + ni + " " + nj +
                        r" k0 ([-+0-9.eE]+)", out2).group(1)
        want = float(k0v) + kT * (T2 - 273.15)
        check(f"T={T2} pair {ni}/{nj} kijT (1e-12)",
              abs(float(m.group(2)) - want) <= 1e-12 * max(1.0, abs(want)),
              f"{m.group(2)} vs {want!r}")
    for f in parse(out2):
        verify_flash(f, f"T={T2} p={f['p']:.4g}")

# ---- directionality: kij strictly decreasing for kT < 0 ----------------------
ni, nj = "methane", "c2y"
k0d, kT, method = pairs[(ni, nj)]
k250, k350 = k0d + kT * (250 - 273.15), k0d + kT * (350 - 273.15)
check("kij(T) strictly decreasing where kT < 0", k250 > k350, f"{k250} {k350}")

# ---- GOLDEN: kT == 0 twin is bitwise the historical constant block ----------
zero = re.sub(r"^binaryInteractionT\s*\{.*?^\}\n", "", src, flags=re.S | re.M)
const = "binaryInteraction {\n"
byRow = {}
for (a, b), (k0d, kT, method) in pairs.items():
    if method:
        # take the kernel's own echoed k0 (round-trip precision) so the twin
        # is bitwise the same constant, not a re-derived ulp variant
        m0 = re.search(r"pvt binaryInteractionT pair " + a + " " + b +
                       r" k0 ([-+0-9.eE]+)", out)
        v = m0.group(1)
    else:
        v = repr(k0d or 0.0)
    byRow.setdefault(a, []).append(f"{b} {v};")
for a, entries in byRow.items():
    const += f"    {a} {{ {' '.join(entries)} }}\n"
const += "}\n"
ktwin = zero + const
with open("/tmp/_cf_bict_kt0.dict", "w") as fh:
    fh.write(re.sub(r"kT [-+0-9.eE]+;", "kT 0.0;", src))
with open("/tmp/_cf_bict_const.dict", "w") as fh:
    fh.write(ktwin)
rcA, outA = run("/tmp/_cf_bict_kt0.dict")
rcB, outB = run("/tmp/_cf_bict_const.dict")
check("kT=0 twin ran", rcA == 0 and rcB == 0)
check("kT=0 twin flash lines == constant-block twin BITWISE",
      [l for l in outA.splitlines() if "flash" in l or " x " in l or " y " in l
       or "liquid" in l or "vapour" in l]
      == [l for l in outB.splitlines() if "flash" in l or " x " in l or " y " in l
          or "liquid" in l or "vapour" in l])
check("declared T arm is observable vs constant",
      [l for l in out.splitlines() if "flash" in l]
      != [l for l in outB.splitlines() if "flash" in l])

# ---- gated twin -------------------------------------------------------------
def strip_block(text, key):
    m = re.search(r"^" + re.escape(key), text, re.M)
    i = m.start()
    j = text.index("{", i)
    depth = 0
    while j < len(text):
        if text[j] == "{":
            depth += 1
        elif text[j] == "}":
            depth -= 1
            if depth == 0:
                return text[:i] + text[j + 1:]
        j += 1
    raise SystemExit("unbalanced: " + key)


strip = strip_block(src, "binaryInteractionT {")
with open("/tmp/_cf_bict_strip.dict", "w") as fh:
    fh.write(strip)
rcC, outC = run("/tmp/_cf_bict_strip.dict")
check("stripped ran", rcC == 0)
check("stripped emits no pair lines", "binaryInteractionT" not in outC)
check("declared T arm observable vs no block",
      [l for l in out.splitlines() if "flash" in l]
      != [l for l in outC.splitlines() if "flash" in l])

# ---- loud rejections ----------------------------------------------------------
def reject(name, bad, needle):
    path = "/tmp/_cf_bict_bad.dict"
    with open(path, "w") as fh:
        fh.write(bad)
    r, e = run(path)
    check(name, r != 0 and needle in e, e[-140:] if r else "RAN OK")


reject("reject self-pair",
       src.replace("c2y { k0 0.0983; kT -2.1e-4; };",
                   "methane { k0 0.0983; kT -2.1e-4; };"), "self-pair")
reject("reject unknown method",
       src.replace("method chuehPrausnitz;", "method london1930;"), "london1930")
reject("reject unknown pair key",
       src.replace("k0 0.0983;", "k1 0.0983;"), "k1")
reject("reject both k0 and method",
       src.replace("method chuehPrausnitz;", "k0 0.03; method chuehPrausnitz;"),
       "both k0 and method")
reject("reject pair name outside composition",
       src.replace("c1x { c2y { method chuehPrausnitz; }; };",
                   "c1x { ghost { method chuehPrausnitz; }; };"), "ghost")
reject("reject chuehPrausnitz without declared criticalCompressibility",
       src.replace("c1x { c2y { method chuehPrausnitz; }; };",
                   "c1x { methane { method chuehPrausnitz; }; };"),
       "criticalCompressibility")
reject("reject empty pair block",
       src.replace("c1x { kT 1.0e-4; };", "c1x { };"), "declares nothing")

print(f"\n{NCHECK[0] - len(fails)}/{NCHECK[0]} checks passed")
if fails:
    raise SystemExit("FAILED: " + ", ".join(fails))
