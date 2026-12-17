#!/usr/bin/env python3
"""5.513 (DEMISTER): independent verification of the wire-mesh demister pad
pressure drop and per-droplet inertial capture efficiency.

Every printed `demister` and `demisterPoint` line is re-derived from the
case declarations alone:

  * gas velocity V_g = Q/S, wire Reynolds number Re_w = rho_g V_g D_w/mu_g;
  * friction factor by the declared law:
      correlation  f = 5.3 Re_w^(-0.32)  (HG/T 21586 B.1-1; 化工工艺设计手册
                                           eq. (48-8); Shenghui 2008)
      metal        f = 1.5               (Boegger brochure; jdzj.com manual)
      sulfuric     f = 2.3 - 0.16 V_g    (HG/T 21586 B.1-1 for 0.16 mm wire)
    and the pad pressure drop on the same geometric form
      dP = f V_g^2 H rho_g (1 - eps)/D_w [Pa];
  * inertial impaction parameter Psi = rho_l d^2 V_g/(18 mu_g D_w),
    Landahl-Hermann single-wire target eta_I = Psi^3/(Psi^3 + 0.77 Psi^2
    + 0.22) (also verified through the rationalised 1/(1 + 0.77/Psi +
    0.22/Psi^3) form), swept-fibre fraction f_s = 4 alpha H/(pi D_w
    (1 - alpha)) with alpha = 1 - eps, grade efficiency eta = 1 - exp(-f_s
    eta_I), and the fraction-weighted overall efficiency;
  * monotonicity of eta and eta_I in droplet diameter, bounds 0 <= eta < 1,
    and the arm contrasts: Metal pins f = 1.5 exactly; Sulfuric pins
    f = 2.3 - 0.16*1.5 = 2.06; SP and DP share V = 2 m/s but differ in
    solid fraction and sweep;
  * stripping the demisters block leaves every other output line
    byte-identical (gated twin);
  * twenty-one loud refusals (every kernel guard reachable through the
    dictionary, the empty-list dictionary guard, the unknown-entry guard,
    the missing-key guard and the sulfuric non-positive friction guard).

usage: check_demister.py <pointExe> <case.dict>
"""
import math
import os
import re
import subprocess
import sys
import tempfile

if len(sys.argv) != 3:
    raise SystemExit(__doc__)

POINT_EXE, CASE = sys.argv[1:3]
CASE = os.path.abspath(CASE)

fails = []
NCHECK = [0]


def check(name, cond, detail=""):
    NCHECK[0] += 1
    if not cond:
        print(f"FAIL: {name} {detail}")
        fails.append(name)


def near(got, want, rtol=1e-9, atol=1e-12):
    return abs(got - want) <= rtol * abs(want) + atol


def cnum(name, got, want, rtol=1e-9, atol=1e-12):
    check(name, got is not None and near(got, want, rtol, atol),
          f"got {got} want {want}")


def block_body(src, key):
    m = re.search(r"\b" + re.escape(key) + r"\s*\{", src)
    if not m:
        return None
    start = src.index("{", m.start())
    depth = 0
    for j in range(start, len(src)):
        if src[j] == "{":
            depth += 1
        elif src[j] == "}":
            depth -= 1
            if depth == 0:
                return src[start + 1:j]
    raise SystemExit(f"case: unbalanced block '{key}'")


def block_span(src, key):
    m = re.search(r"\b" + re.escape(key) + r"\s*\{", src)
    if not m:
        return None
    start = src.index("{", m.start())
    depth = 0
    for j in range(start, len(src)):
        if src[j] == "{":
            depth += 1
        elif src[j] == "}":
            depth -= 1
            if depth == 0:
                return (m.start(), j + 1)
    raise SystemExit(f"case: unbalanced block '{key}'")


def top_names(src):
    names = []
    depth = 0
    for m in re.finditer(r"[{}]|([A-Za-z_][A-Za-z0-9_]*)\s*\{", src):
        tok = m.group(0)
        if tok == "{":
            depth += 1
        elif tok == "}":
            depth -= 1
        else:
            if depth == 0:
                names.append(m.group(1))
            depth += 1
    return names


def scalar(src, key, default=None):
    m = re.search(r"\b" + re.escape(key) + r"\s+([-+0-9.eE]+)\s*;", src)
    if m:
        return float(m.group(1))
    if default is None:
        raise SystemExit(f"case has no scalar '{key}'")
    return default


def word(src, key, default=None):
    m = re.search(r"\b" + re.escape(key) + r"\s+([A-Za-z_][A-Za-z0-9_]*)\s*;",
                  src)
    if m:
        return m.group(1)
    if default is None:
        raise SystemExit(f"case has no word '{key}'")
    return default


def num_list(src, key):
    m = re.search(r"\b" + re.escape(key) + r"\s*\(([^)]*)\)", src)
    if not m:
        return None
    return [float(x) for x in m.group(1).split()]


def strip_comments(src):
    return re.sub(r"//[^\n]*|#[^\n]*", "", src)


text = strip_comments(open(CASE).read())
body = block_body(text, "demisters")
if body is None:
    raise SystemExit("case has no demisters{} block")
arm_bodies = {n: block_body(body, n) for n in top_names(body)}

# ---------------------------------------------------------------- run exe
proc = subprocess.run([POINT_EXE, CASE], capture_output=True, text=True)
if proc.returncode != 0:
    raise SystemExit(f"point exe failed rc={proc.returncode}\n"
                     f"{proc.stdout}\n{proc.stderr}")

got = {}
got_points = {}
for line in proc.stdout.splitlines():
    tok = line.replace("[chflow]", "").split()
    if not tok:
        continue
    if tok[0] == "demister":
        name = tok[1]
        d = {}
        rest = tok[4:]  # skip name, "law", <law>
        for a, b in zip(rest[0::2], rest[1::2]):
            d[a] = float(b)
        d["lawName"] = tok[3]
        got[name] = d
    elif tok[0] == "demisterPoint":
        name = tok[1]
        d = {}
        rest = tok[2:]
        for a, b in zip(rest[0::2], rest[1::2]):
            d[a] = float(b)
        got_points.setdefault(name, []).append(d)

check("all demister arms printed", len(got) == len(arm_bodies),
      f"got {len(got)} want {len(arm_bodies)}")
check("no extra point arms", set(got_points) <= set(arm_bodies))


# ------------------------------------------------------- independent model
def parse_arm(arm):
    return dict(
        gasRate=scalar(arm, "gasRate"),
        gasArea=scalar(arm, "gasArea"),
        gasDensity=scalar(arm, "gasDensity"),
        gasViscosity=scalar(arm, "gasViscosity"),
        liquidDensity=scalar(arm, "liquidDensity"),
        padThickness=scalar(arm, "padThickness"),
        wireDiameter=scalar(arm, "wireDiameter"),
        voidage=scalar(arm, "voidage"),
        law=word(arm, "frictionLaw", "correlation"),
        droplets=num_list(arm, "droplets") or [],
        fractions=num_list(arm, "fractions") or [],
    )


def model(c):
    m = {}
    m["uGas"] = c["gasRate"] / c["gasArea"]
    m["rew"] = (c["gasDensity"] * m["uGas"] * c["wireDiameter"]
                / c["gasViscosity"])
    if c["law"] == "correlation":
        m["fric"] = 5.3 * m["rew"] ** (-0.32)
    elif c["law"] == "metal":
        m["fric"] = 1.5
    else:
        m["fric"] = 2.3 - 0.16 * m["uGas"]
    m["dP"] = (m["fric"] * m["uGas"] ** 2 * c["padThickness"]
               * c["gasDensity"] * (1.0 - c["voidage"]) / c["wireDiameter"])
    m["alpha"] = 1.0 - c["voidage"]
    m["sweep"] = (4.0 * m["alpha"] * c["padThickness"]
                  / (math.pi * c["wireDiameter"] * c["voidage"]))
    pts = []
    wsum = 0.0
    fsum = sum(c["fractions"])
    for d, fr in zip(c["droplets"], c["fractions"]):
        psi = (c["liquidDensity"] * d * d * m["uGas"]
               / (18.0 * c["gasViscosity"] * c["wireDiameter"]))
        if psi >= 1.0:
            eta_i = 1.0 / (1.0 + 0.77 / psi + 0.22 / psi ** 3)
        else:
            eta_i = psi ** 3 / (psi ** 3 + 0.77 * psi ** 2 + 0.22)
        eta = 1.0 - math.exp(-m["sweep"] * eta_i)
        pts.append(dict(d=d, fr=fr, psi=psi, etaI=eta_i, eta=eta))
        wsum += fr * eta
    m["points"] = pts
    m["overall"] = wsum / fsum
    return m


models = {}
for name in top_names(body):
    arm = arm_bodies[name]
    c = parse_arm(arm)
    m = model(c)
    models[name] = (c, m)
    g = got.get(name)
    check(f"{name}: main line printed", g is not None)
    if g is None:
        continue
    check(f"{name}: law name echo", g["lawName"] == c["law"],
          f"got {g['lawName']} want {c['law']}")
    cnum(f"{name}: gas velocity", g["uGas"], m["uGas"], 1e-10)
    cnum(f"{name}: wire Reynolds", g["rew"], m["rew"], 1e-10)
    cnum(f"{name}: friction factor", g["fric"], m["fric"], 1e-9)
    cnum(f"{name}: pressure drop", g["dP"], m["dP"], 1e-9)
    cnum(f"{name}: dP from printed friction", g["dP"],
         g["fric"] * g["uGas"] ** 2 * c["padThickness"] * c["gasDensity"]
         * (1.0 - c["voidage"]) / c["wireDiameter"], 1e-10)
    cnum(f"{name}: solid fraction", g["alpha"], m["alpha"], 1e-12)
    cnum(f"{name}: swept-fibre fraction", g["sweep"], m["sweep"], 1e-10)
    check(f"{name}: pressure drop positive", g["dP"] > 0.0)
    check(f"{name}: sweep positive", g["sweep"] > 0.0)
    cnum(f"{name}: overall efficiency", g["overall"], m["overall"], 1e-9)
    check(f"{name}: overall in [0,1]",
          0.0 <= g["overall"] <= 1.0 + 1e-12)

    pl = got_points.get(name, [])
    check(f"{name}: droplet count", len(pl) == len(c["droplets"]),
          f"got {len(pl)} want {len(c['droplets'])}")
    if len(pl) != len(c["droplets"]):
        continue
    for mp, p in zip(m["points"], pl):
        cnum(f"{name}: d echo", p["d"], mp["d"], 1e-15, 1e-18)
        cnum(f"{name}: d={mp['d']} Psi", p["psi"], mp["psi"], 1e-9)
        cnum(f"{name}: d={mp['d']} eta_I", p["etaI"], mp["etaI"], 1e-9)
        cnum(f"{name}: d={mp['d']} eta", p["eta"], mp["eta"], 1e-9)
        # identities from printed numbers
        psi = (c["liquidDensity"] * p["d"] ** 2 * g["uGas"]
               / (18.0 * c["gasViscosity"] * c["wireDiameter"]))
        cnum(f"{name}: d={mp['d']} Psi definition", p["psi"], psi, 1e-10)
        eta_i_direct = p["psi"] ** 3 / (p["psi"] ** 3
                                        + 0.77 * p["psi"] ** 2 + 0.22)
        cnum(f"{name}: d={mp['d']} eta_I direct", p["etaI"], eta_i_direct,
             1e-9)
        cnum(f"{name}: d={mp['d']} eta from sweep", p["eta"],
             1.0 - math.exp(-g["sweep"] * p["etaI"]), 1e-9)
        check(f"{name}: d={mp['d']} eta in [0,1]",
              0.0 <= p["eta"] < 1.0 and 0.0 < p["etaI"] < 1.0,
              f"eta {p['eta']} etaI {p['etaI']}")

    # monotonicity in droplet diameter
    order = sorted(zip(m["points"], pl), key=lambda z: z[0]["d"])
    for (m1, p1), (m2, p2) in zip(order, order[1:]):
        check(f"{name}: Psi increasing {m1['d']}->{m2['d']}",
              p2["psi"] > p1["psi"])
        check(f"{name}: eta_I increasing {m1['d']}->{m2['d']}",
              p2["etaI"] > p1["etaI"])
        check(f"{name}: eta increasing {m1['d']}->{m2['d']}",
              p2["eta"] >= p1["eta"])

    # weighted overall from printed efficiencies
    fsum = sum(c["fractions"])
    overall = sum(fr * p["eta"]
                  for fr, p in zip(c["fractions"], pl)) / fsum
    cnum(f"{name}: overall weighted from printed etas", g["overall"],
         overall, 1e-9)

# explicit arm anchors
if "Metal" in models:
    cnum("Metal constant friction 1.5", got["Metal"]["fric"], 1.5, 1e-15)
    cnum("Metal reference pressure drop", got["Metal"]["dP"],
         1.5 * 2.0 ** 2 * 0.10 * 20.0 * (1.0 - 0.984) / 0.28e-3, 1e-9)
if "Sulfuric" in models:
    cnum("Sulfuric friction 2.3 - 0.16*1.5", got["Sulfuric"]["fric"], 2.06,
         1e-15)
if "SP" in models and "DP" in models:
    sp = got["SP"]
    dp = got["DP"]
    cnum("SP velocity 2 m/s", sp["uGas"], 2.0, 1e-15)
    cnum("DP velocity 2 m/s", dp["uGas"], 2.0, 1e-15)
    cnum("SP voidage echo alpha", sp["alpha"], 1.0 - 0.9788, 1e-12)
    cnum("DP voidage echo alpha", dp["alpha"], 1.0 - 0.9765, 1e-12)
    check("SP sweep exceeds DP sweep", sp["sweep"] > dp["sweep"],
          f"{sp['sweep']} vs {dp['sweep']}")
    check("SP pressure drop exceeds DP pressure drop", sp["dP"] > dp["dP"],
          f"{sp['dP']} vs {dp['dP']}")
if "SP" in models:
    sp = got["SP"]
    check("SP sub-5um capture efficiency below 0.5",
          got_points["SP"][0]["eta"] < 0.5,
          f"{got_points['SP'][0]['eta']}")
    check("SP 5um+ capture efficiency above 0.99",
          got_points["SP"][1]["eta"] > 0.99,
          f"{got_points['SP'][1]['eta']}")
    check("SP reference overall efficiency in 0.90-0.99",
          0.90 < sp["overall"] < 0.99, f"{sp['overall']}")

# ------------------------------------------------------- gated twin
span = block_span(text, "demisters")
stripped = text[:span[0]] + text[span[1]:]
with tempfile.TemporaryDirectory() as tmp:
    twin_path = os.path.join(tmp, "twin.dict")
    open(twin_path, "w").write(stripped)
    tw = subprocess.run([POINT_EXE, twin_path], capture_output=True, text=True)
    check("twin runs", tw.returncode == 0)
    orig_other = [ln for ln in proc.stdout.splitlines()
                  if ln.replace("[chflow]", "").split()[:1]
                  not in (["demister"], ["demisterPoint"])]
    check("gated twin byte-identical",
          orig_other == tw.stdout.splitlines(),
          f"orig {len(orig_other)} lines, twin {len(tw.stdout.splitlines())}")

# ------------------------------------------------------- refusals
base = """demisters
{
    A
    {
        gasRate 12.0; gasArea 6.0;
        gasDensity 10.57; gasViscosity 1.2e-5; liquidDensity 1000.0;
        padThickness 0.15; wireDiameter 0.19e-3; voidage 0.9788;
        droplets (1.0e-6 5.0e-6 2.0e-5);
        fractions (0.2 0.3 0.5);
    }
}
"""
rejections = [
    ("zero gasRate", base.replace("gasRate 12.0;", "gasRate 0.0;", 1),
     "demister: gasRate must be positive and finite"),
    ("zero gasArea", base.replace("gasArea 6.0;", "gasArea 0.0;", 1),
     "demister: gasArea must be positive and finite"),
    ("zero gasDensity", base.replace("gasDensity 10.57;",
                                     "gasDensity 0.0;", 1),
     "demister: gasDensity must be positive and finite"),
    ("zero gasViscosity", base.replace("gasViscosity 1.2e-5;",
                                       "gasViscosity 0.0;", 1),
     "demister: gasViscosity must be positive and finite"),
    ("zero liquidDensity", base.replace("liquidDensity 1000.0;",
                                        "liquidDensity 0.0;", 1),
     "demister: liquidDensity must be positive and finite"),
    ("zero padThickness", base.replace("padThickness 0.15;",
                                       "padThickness 0.0;", 1),
     "demister: padThickness must be positive and finite"),
    ("zero wireDiameter", base.replace("wireDiameter 0.19e-3;",
                                       "wireDiameter 0.0;", 1),
     "demister: wireDiameter must be positive and finite"),
    ("zero voidage", base.replace("voidage 0.9788;", "voidage 0.0;", 1),
     "demister: voidage must sit strictly between 0 and 1"),
    ("unity voidage", base.replace("voidage 0.9788;", "voidage 1.0;", 1),
     "demister: voidage must sit strictly between 0 and 1"),
    ("voidage above unity", base.replace("voidage 0.9788;",
                                         "voidage 1.2;", 1),
     "demister: voidage must sit strictly between 0 and 1"),
    ("unknown frictionLaw",
     base.replace("voidage 0.9788;", "voidage 0.9788; frictionLaw foo;", 1),
     "demister: unknown frictionLaw 'foo' (expected correlation, metal or "
     "sulfuric)"),
    ("empty droplets", base.replace("droplets (1.0e-6 5.0e-6 2.0e-5);",
                                    "droplets ( );", 1),
     "dictionary: key 'droplets' is not a numeric list"),
    ("zero droplet diameter",
     base.replace("droplets (1.0e-6 5.0e-6 2.0e-5);",
                  "droplets (0.0 5.0e-6 2.0e-5);", 1),
     "demister: droplet diameters must be positive and finite"),
    ("negative droplet diameter",
     base.replace("droplets (1.0e-6 5.0e-6 2.0e-5);",
                  "droplets (-1.0e-6 5.0e-6 2.0e-5);", 1),
     "demister: droplet diameters must be positive and finite"),
    ("fractions missing",
     base.replace("        fractions (0.2 0.3 0.5);\n", "", 1),
     "dictionary: missing required key 'fractions'"),
    ("fractions length mismatch",
     base.replace("fractions (0.2 0.3 0.5);", "fractions (0.5 0.5);", 1),
     "demister: fractions must match the droplets list"),
    ("negative fraction",
     base.replace("fractions (0.2 0.3 0.5);", "fractions (1.2 -0.2 0.0);",
                  1),
     "demister: fractions must be non-negative and finite"),
    ("zero fraction sum",
     base.replace("fractions (0.2 0.3 0.5);", "fractions (0.0 0.0 0.0);",
                  1),
     "demister: fractions must sum to a positive value"),
    ("unknown arm entry",
     base.replace("voidage 0.9788;", "voidage 0.9788; foobar 1.0;", 1),
     "pointElements: demister 'A' has an unknown entry 'foobar'"),
    ("missing required key",
     base.replace("        padThickness 0.15; wireDiameter 0.19e-3; "
                  "voidage 0.9788;\n",
                  "        wireDiameter 0.19e-3; voidage 0.9788;\n", 1),
     "dictionary: missing required key 'padThickness'"),
    ("sulfuric law non-positive friction",
     base.replace("voidage 0.9788;",
                  "voidage 0.9788; frictionLaw sulfuric;", 1)
         .replace("gasRate 12.0;", "gasRate 90.0;", 1),
     "demister: sulfuric friction law yields a non-positive friction "
     "factor (gasVelocity must sit below 14.375 m/s)"),
]

with tempfile.TemporaryDirectory() as tmp:
    path = os.path.join(tmp, "probe.dict")
    for what, mutated, needle in rejections:
        if mutated == base:
            raise SystemExit(f"probe '{what}' did not mutate the case")
        open(path, "w").write(mutated)
        rr = subprocess.run([POINT_EXE, path], capture_output=True, text=True)
        ok = rr.returncode != 0 and needle in (rr.stdout + rr.stderr)
        check(f"rejecting {what}", ok,
              f"rc={rr.returncode} needle='{needle}'")

if fails:
    raise SystemExit(f"demister FAILED ({len(fails)}): {fails[:12]}")
print(f"demister OK: {NCHECK[0]} checks passed")
