#!/usr/bin/env python3
"""5.510 (DRPSET): independent verification of the droplet free-settling and
gravity-separation point element.

Every printed `dropletSettling` and `dropletSettlingPoint` line is
re-derived from the case declarations alone:

  * Schiller-Naumann / Newton drag pair:
      C_D = (24/Re) (1 + 0.15 Re^0.687)  for Re <= 1000,
      C_D = 0.44                         for Re > 1000,
    with the implicit force balance
      u_t = sqrt(4 g d (rho_l - rho_g) / (3 rho_g C_D(Re))),
      Re = rho_g u_t d / mu_g,
    solved independently here by Newton iteration on u (the kernel bisects),
    then verified by the drag-balance residual at 1e-12;
  * the Stokes reference u_s = g d^2 (rho_l - rho_g)/(18 mu_g) and the ratio
    u_t/u_s in (0, 1];
  * the Newton-branch anchors: for Re > 1000 the printed C_D is exactly 0.44
    and u_t equals the closed form sqrt(4 g d (rho_l-rho_g)/(3 rho_g 0.44));
  * gravity separation: u_g = Q_g/A_g, t_res = L_eff/u_g,
    u_set = H_g/t_res, cut diameter d_cut solving u_t(d_cut) = u_set
    (independently solved by log-bisection and bracketed at +-1 %),
    grade efficiency eta(d) = min(1, u_t t_res / H_g) and the
    fraction-normalised overall efficiency;
  * eta(d) == 1 iff d >= d_cut over the declared droplets; u_t strictly
    increasing in d; the separation-off arm prints zero geometry outputs
    and zero eta while the default gravity 9.80665 is echoed;
  * stripping the dropletSettling block leaves every other output line
    byte-identical (gated twin);
  * twenty loud refusals (bad densities/viscosity/gravity, liquid not
    heavier than gas, empty/non-positive droplets, non-positive separation
    rate/area/length/height, fractions missing/mismatched/negative/zero
    sum, unknown entries in the arm and in separation, and the 10 m cut
    diameter envelope).

usage: check_droplet_settling.py <pointExe> <case.dict>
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


def has_key(src, key):
    return re.search(r"\b" + re.escape(key) + r"\s+[-+0-9.eE]+\s*;", src) \
        is not None


def num_list(src, key):
    m = re.search(r"\b" + re.escape(key) + r"\s*\(([^)]*)\)", src)
    if not m:
        return None
    return [float(x) for x in m.group(1).split()]


def strip_comments(src):
    return re.sub(r"//[^\n]*|#[^\n]*", "", src)


text = strip_comments(open(CASE).read())
body = block_body(text, "dropletSettling")
if body is None:
    raise SystemExit("case has no dropletSettling{} block")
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
    if tok[0] == "dropletSettling":
        name = tok[1]
        d = {}
        rest = tok[2:]
        for a, b in zip(rest[0::2], rest[1::2]):
            d[a] = float(b)
        got[name] = d
    elif tok[0] == "dropletSettlingPoint":
        name = tok[1]
        d = {}
        rest = tok[2:]
        for a, b in zip(rest[0::2], rest[1::2]):
            d[a] = float(b)
        got_points.setdefault(name, []).append(d)

check("all dropletSettling arms printed", len(got) == len(arm_bodies),
      f"got {len(got)} want {len(arm_bodies)}")
check("no extra point arms", set(got_points) <= set(arm_bodies))


# ------------------------------------------------------- independent model
def drag_cd(re):
    if re <= 1000.0:
        return 24.0 / re * (1.0 + 0.15 * re ** 0.687)
    return 0.44


def model_u(d, rho_g, mu, rho_l, g):
    """Independent Newton solve of u = sqrt(4 g d drho / (3 rho_g C_D(Re)))."""
    drho = rho_l - rho_g
    u = math.sqrt(g * d * d * drho / (18.0 * mu))  # Stokes start
    for _ in range(200):
        re_ = rho_g * u * d / mu
        cd = drag_cd(re_)
        rhs = math.sqrt(4.0 * g * d * drho / (3.0 * rho_g * cd))
        # f(u) = rhs(u) - u; derivative estimated from a small step
        h = 1e-7 * max(u, 1e-12)
        re2 = rho_g * (u + h) * d / mu
        cd2 = drag_cd(re2)
        rhs2 = math.sqrt(4.0 * g * d * drho / (3.0 * rho_g * cd2))
        df = ((rhs2 - (u + h)) - (rhs - u)) / h
        if not (abs(df) > 1e-30):
            break
        step = (rhs - u) / (-df)
        step = max(-0.5 * u, min(0.5 * u, step))
        un = u + step
        if un <= 0.0:
            un = 0.5 * u
        if abs(un - u) <= 1e-14 * un:
            u = un
            break
        u = un
    return u


def model_point(d, rho_g, mu, rho_l, g):
    drho = rho_l - rho_g
    u = model_u(d, rho_g, mu, rho_l, g)
    re_ = rho_g * u * d / mu
    cd = drag_cd(re_)
    stokes = g * d * d * drho / (18.0 * mu)
    return dict(u=u, re=re_, cd=cd, stokes=stokes, ratio=u / stokes)


def parse_arm(arm):
    rho_g = scalar(arm, "gasDensity")
    mu = scalar(arm, "gasViscosity")
    rho_l = scalar(arm, "liquidDensity")
    g = scalar(arm, "gravity", 9.80665)
    droplets = num_list(arm, "droplets")
    if droplets is None:
        raise SystemExit("case arm has no droplets list")
    sep = block_body(arm, "separation")
    out = dict(rho_g=rho_g, mu=mu, rho_l=rho_l, g=g, droplets=droplets,
               sep=None)
    if sep is not None:
        out["sep"] = dict(
            q=scalar(sep, "gasRate"), area=scalar(sep, "gasArea"),
            leff=scalar(sep, "effectiveLength"),
            hg=scalar(sep, "gasHeight"),
            fr=num_list(sep, "fractions") or [])
    return out


models = {}
for name in top_names(body):
    arm = arm_bodies[name]
    m = parse_arm(arm)
    models[name] = m
    g_line = got.get(name)
    check(f"{name}: main line printed", g_line is not None)
    if g_line is None:
        continue
    cnum(f"{name}: gravity echo", g_line["gravity"], m["g"])
    sep = m["sep"]
    check(f"{name}: separation flag",
          g_line["separation"] == (1.0 if sep is not None else 0.0))
    pl = got_points.get(name, [])
    check(f"{name}: droplet count", len(pl) == len(m["droplets"]),
          f"got {len(pl)} want {len(m['droplets'])}")
    if len(pl) != len(m["droplets"]):
        continue

    # per-droplet lines
    for d, p in zip(m["droplets"], pl):
        cnum(f"{name}: d echo", p["d"], d)
        mp = model_point(d, m["rho_g"], m["mu"], m["rho_l"], m["g"])
        cnum(f"{name}: d={d} terminal velocity", p["u"], mp["u"], 1e-9)
        cnum(f"{name}: d={d} Re", p["re"], mp["re"], 1e-9)
        cnum(f"{name}: d={d} C_D", p["cd"], mp["cd"], 1e-9)
        cnum(f"{name}: d={d} Stokes reference", p["stokes"], mp["stokes"],
             1e-9)
        cnum(f"{name}: d={d} ratio", p["ratio"], mp["ratio"], 1e-9)

        # drag balance residual directly from the printed numbers
        re_ = m["rho_g"] * p["u"] * d / m["mu"]
        cnum(f"{name}: d={d} Re definition", p["re"], re_, 1e-9)
        cd_expect = drag_cd(re_)
        cnum(f"{name}: d={d} drag law", p["cd"], cd_expect, 1e-9)
        rhs = math.sqrt(4.0 * m["g"] * d * (m["rho_l"] - m["rho_g"])
                        / (3.0 * m["rho_g"] * p["cd"]))
        cnum(f"{name}: d={d} force balance", p["u"], rhs, 1e-10)
        check(f"{name}: d={d} ratio in (0,1]",
              0.0 < p["ratio"] <= 1.0 + 1e-12, f"ratio {p['ratio']}")
        cnum(f"{name}: d={d} stokes ratio identity",
             p["u"] / p["stokes"], p["ratio"], 1e-9)

        # Newton-branch anchor: C_D exactly 0.44 and closed-form speed
        if re_ > 1000.0:
            cnum(f"{name}: d={d} Newton C_D", p["cd"], 0.44, 1e-15)
            u_newton = math.sqrt(4.0 * m["g"] * d * (m["rho_l"] - m["rho_g"])
                                 / (3.0 * m["rho_g"] * 0.44))
            cnum(f"{name}: d={d} Newton closed form", p["u"], u_newton,
                 1e-9)

        # separation outputs
        if sep is None:
            cnum(f"{name}: d={d} eta off", p["eta"], 0.0, 1e-15)
        else:
            u_g = sep["q"] / sep["area"]
            t_res = sep["leff"] / u_g
            eta = min(1.0, p["u"] * t_res / sep["hg"])
            cnum(f"{name}: d={d} eta", p["eta"], eta, 1e-9)

    # monotone terminal velocity in diameter
    order = sorted(zip(m["droplets"], pl), key=lambda z: z[0])
    for (d1, p1), (d2, p2) in zip(order, order[1:]):
        if d2 > d1:
            check(f"{name}: u_t increasing {d1}->{d2}", p2["u"] > p1["u"])

    if sep is None:
        for key in ("uGas", "tRes", "uSet", "dCut", "overall"):
            cnum(f"{name}: {key} zero without separation", g_line[key], 0.0,
                 1e-15)
        continue

    # separation arm re-derivation
    u_g = sep["q"] / sep["area"]
    t_res = sep["leff"] / u_g
    u_set = sep["hg"] / t_res
    cnum(f"{name}: uGas", g_line["uGas"], u_g, 1e-10)
    cnum(f"{name}: tRes", g_line["tRes"], t_res, 1e-10)
    cnum(f"{name}: uSet", g_line["uSet"], u_set, 1e-10)

    # independent cut diameter: log-bisection on u_t(d) = u_set
    d_lo = 1e-8
    d_hi = 0.5
    for _ in range(200):
        d_mid = math.sqrt(d_lo * d_hi)
        if model_u(d_mid, m["rho_g"], m["mu"], m["rho_l"], m["g"]) < u_set:
            d_lo = d_mid
        else:
            d_hi = d_mid
    d_cut = math.sqrt(d_lo * d_hi)
    cnum(f"{name}: dCut", g_line["dCut"], d_cut, 1e-8)
    u_cut = model_u(g_line["dCut"], m["rho_g"], m["mu"], m["rho_l"], m["g"])
    check(f"{name}: dCut solves u_t(dCut)=uSet",
          near(u_cut, u_set, 1e-9), f"u_cut {u_cut} uSet {u_set}")
    u_belo = model_u(0.99 * g_line["dCut"], m["rho_g"], m["mu"],
                     m["rho_l"], m["g"])
    u_abov = model_u(1.01 * g_line["dCut"], m["rho_g"], m["mu"],
                     m["rho_l"], m["g"])
    check(f"{name}: dCut bracketed at -1%", u_belo < u_set,
          f"{u_belo} vs {u_set}")
    check(f"{name}: dCut bracketed at +1%", u_abov > u_set,
          f"{u_abov} vs {u_set}")

    # eta == 1 iff d >= dCut over the declared droplets
    for d, p in zip(m["droplets"], pl):
        if d > 1.02 * g_line["dCut"]:
            cnum(f"{name}: d={d} above cut eta=1", p["eta"], 1.0, 1e-15)
        if d < 0.98 * g_line["dCut"]:
            check(f"{name}: d={d} below cut eta<1", p["eta"] < 1.0,
                  f"eta {p['eta']}")

    # weighted overall efficiency
    fr = sep["fr"]
    check(f"{name}: fractions count", len(fr) == len(pl))
    if len(fr) == len(pl):
        fsum = sum(fr)
        overall = sum(f * p["eta"] for f, p in zip(fr, pl)) / fsum
        cnum(f"{name}: overall efficiency", g_line["overall"], overall,
             1e-9)
        check(f"{name}: overall in (0,1]",
              0.0 < g_line["overall"] <= 1.0)

# explicit anchors
if "DragOnly" in models:
    check("DragOnly default gravity echoed 9.80665",
          got["DragOnly"]["gravity"] == 9.80665)
if "GasSep" in models:
    m = models["GasSep"]
    sep = m["sep"]
    check("GasSep gravity echo 9.81", got["GasSep"]["gravity"] == 9.81)
    # Newton branch membership: last two droplets have Re > 1000
    pl = got_points["GasSep"]
    check("GasSep large droplets on Newton branch",
          pl[-1]["re"] > 1000.0 and pl[-2]["re"] > 1000.0
          and pl[0]["re"] < 1000.0)

# ------------------------------------------------------- gated twin
span = block_span(text, "dropletSettling")
stripped = text[:span[0]] + text[span[1]:]
with tempfile.TemporaryDirectory() as tmp:
    twin_path = os.path.join(tmp, "twin.dict")
    open(twin_path, "w").write(stripped)
    tw = subprocess.run([POINT_EXE, twin_path], capture_output=True, text=True)
    check("twin runs", tw.returncode == 0)
    orig_other = [ln for ln in proc.stdout.splitlines()
                  if ln.replace("[chflow]", "").split()[:1]
                  not in (["dropletSettling"], ["dropletSettlingPoint"])]
    check("gated twin byte-identical",
          orig_other == tw.stdout.splitlines(),
          f"orig {len(orig_other)} lines, twin {len(tw.stdout.splitlines())}")

# ------------------------------------------------------- refusals
base = """dropletSettling
{
    A
    {
        gasDensity 25.0; gasViscosity 1.3e-5; liquidDensity 850.0;
        gravity 9.81;
        droplets (1.0e-4 3.0e-4);
        separation
        {
            gasRate 2.0; gasArea 1.2;
            effectiveLength 3.5; gasHeight 0.9;
            fractions (0.4 0.6);
        }
    }
}
"""
rejections = [
    ("zero gasDensity", base.replace("gasDensity 25.0;",
                                     "gasDensity 0.0;", 1),
     "gasDensity must be positive and finite"),
    ("negative gasViscosity", base.replace("gasViscosity 1.3e-5;",
                                           "gasViscosity -1.3e-5;", 1),
     "gasViscosity must be positive and finite"),
    ("zero liquidDensity", base.replace("liquidDensity 850.0;",
                                        "liquidDensity 0.0;", 1),
     "liquidDensity must be positive and finite"),
    ("liquid lighter than gas",
     base.replace("liquidDensity 850.0;", "liquidDensity 10.0;", 1),
     "liquidDensity must exceed gasDensity"),
    ("zero gravity", base.replace("gravity 9.81;", "gravity 0.0;", 1),
     "gravity must be positive and finite"),
    ("empty droplets", base.replace("droplets (1.0e-4 3.0e-4);",
                                    "droplets ( );", 1),
     "key 'droplets' is not a numeric list"),
    ("zero droplet diameter", base.replace("droplets (1.0e-4 3.0e-4);",
                                           "droplets (0.0 3.0e-4);", 1),
     "droplet diameters must be positive and finite"),
    ("negative droplet diameter",
     base.replace("droplets (1.0e-4 3.0e-4);", "droplets (-1.0e-4 3.0e-4);",
                  1),
     "droplet diameters must be positive and finite"),
    ("zero separation gasRate", base.replace("gasRate 2.0;", "gasRate 0.0;",
                                             1),
     "separation gasRate must be positive and finite"),
    ("zero separation gasArea", base.replace("gasArea 1.2;",
                                             "gasArea 0.0;", 1),
     "separation gasArea must be positive and finite"),
    ("zero separation effectiveLength",
     base.replace("effectiveLength 3.5;", "effectiveLength 0.0;", 1),
     "separation effectiveLength must be positive and finite"),
    ("zero separation gasHeight",
     base.replace("gasHeight 0.9;", "gasHeight 0.0;", 1),
     "separation gasHeight must be positive and finite"),
    ("fractions missing",
     base.replace("            fractions (0.4 0.6);\n", "", 1),
     "separation fractions must match the droplets list"),
    ("fractions length mismatch",
     base.replace("fractions (0.4 0.6);", "fractions (1.0);", 1),
     "separation fractions must match the droplets list"),
    ("negative fraction",
     base.replace("fractions (0.4 0.6);", "fractions (1.4 -0.4);", 1),
     "separation fractions must be non-negative and finite"),
    ("zero fraction sum",
     base.replace("fractions (0.4 0.6);", "fractions (0.0 0.0);", 1),
     "separation fractions must sum to a positive value"),
    ("unknown arm entry",
     base.replace("gasDensity 25.0;", "gasDensity 25.0; foobar 1.0;", 1),
     "dropletSettling 'A' has an unknown entry 'foobar'"),
    ("unknown separation entry",
     base.replace("gasRate 2.0;", "gasRate 2.0; foo 1.0;", 1),
     "dropletSettling 'A' separation has an unknown entry 'foo'"),
    ("missing droplets key", base.replace("        droplets (1.0e-4 3.0e-4);\n",
                                          "", 1),
     "missing required key 'droplets'"),
    ("cut diameter beyond 10 m envelope",
     base.replace("gasRate 2.0;", "gasRate 1.0e9;", 1)
         .replace("effectiveLength 3.5;", "effectiveLength 1.0e-6;", 1)
         .replace("gasHeight 0.9;", "gasHeight 1.0e6;", 1),
     "cut diameter exceeds the 10 m envelope"),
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
    raise SystemExit(f"dropletSettling FAILED ({len(fails)}): {fails[:12]}")
print(f"dropletSettling OK: {NCHECK[0]} checks passed")
