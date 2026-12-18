#!/usr/bin/env python3
"""5.529 (GPACK): gravel-pack completion hydraulics (chflow-1d-point-elements).

usage: check_gravel_pack.py <exe> <case.dict>

With the opt-in top-level block
  gravelPacks { <name> { geometry radial|linear; particleDiameter d_p;
                         voidage eps; viscosity mu; density rho; rate Q;
                         innerRadius r_i; outerRadius r_o; height h;
                         length L; area A; } }
the point-elements app prices the Ergun (1952) packed-bed pressure drop of a
gravel-filled completion:

  -dp/dx = A1 v_s + A2 v_s^2,
  A1 = 150 mu (1-eps)^2 / (eps^3 d_p^2),
  A2 = 1.75 rho (1-eps) / (eps^3 d_p) = beta rho,
  k_KC = d_p^2 eps^3 / (180 (1-eps)^2),
  k_Ergun = d_p^2 eps^3 / (150 (1-eps)^2),

linear: v_s = Q/A, dpVisc = A1 v_s L, dpInert = A2 v_s^2 L;
radial: v_s(r) = Q/(2 pi r h), dpVisc = A1 Q/(2 pi h) ln(r_o/r_i),
        dpInert = A2 (Q/(2 pi h))^2 (1/r_i - 1/r_o), v = Q/(2 pi r_i h);
re = rho v d_p / mu.

The checker parses the case independently and re-derives every entry from the
published Ergun/Kozeny-Carman relations; it also pins the exact identities
(k_KC/k_Ergun = 5/6, dpVisc = mu v L / k_Ergun, dpInert = beta rho v^2 L),
the quantitative ordering of the arms (rate scales, wider hole, coarser and
denser beds), the zero-rate arm, the block-absent twin (no gravelPack lines,
all other lines byte-identical) and the loud refusals of every out-of-envelope
entry.
"""
import math
import os
import re
import subprocess
import sys
import tempfile

if len(sys.argv) != 3:
    raise SystemExit(__doc__)
EXE, CASE = [os.path.abspath(a) for a in sys.argv[1:3]]
TMP = tempfile.mkdtemp(prefix="chflow-gpack-")

NUM = r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?"

FAILS = []
NCHECK = 0


def check(cond, msg):
    global NCHECK
    NCHECK += 1
    if not cond:
        FAILS.append(msg)
        print("FAIL: %s" % msg)


def ok(msg):
    print("  ok: %s" % msg)


def close(a, b, rel=1e-9, abs_=0.0):
    return abs(a - b) <= max(rel * max(abs(a), abs(b)), abs_)


def find_block(text, start=0):
    """Return (key_end_start, inner_start, inner_end) for the first { after
    start, balancing nested braces."""
    i = text.index("{", start)
    depth = 0
    j = i
    while j < len(text):
        if text[j] == "{":
            depth += 1
        elif text[j] == "}":
            depth -= 1
            if depth == 0:
                return i, j
        j += 1
    raise SystemExit("unbalanced braces")


def parse_entries(text, block_name):
    m = re.search(r"\b" + block_name + r"\s*\{", text)
    if not m:
        return {}
    i0, i1 = find_block(text, m.end() - 1)
    inner = text[i0 + 1:i1]
    entries = {}
    k = 0
    while k < len(inner):
        mm = re.search(r"([A-Za-z_]\w*)\s*\{", inner[k:])
        if not mm:
            break
        name = mm.group(1)
        b = find_block(inner, k + mm.end() - 3)
        body = inner[b[0] + 1:b[1]]
        vals = {}
        for sm in re.finditer(r"\b([A-Za-z_]\w*)\s+(" + NUM + r")\s*;",
                              body):
            vals[sm.group(1)] = float(sm.group(2))
        for wm in re.finditer(r"\b([A-Za-z_]\w*)\s+([A-Za-z_]\w*)\s*;",
                              body):
            vals[wm.group(1)] = wm.group(2)
        entries[name] = vals
        k = b[1] + 1
    return entries


def solve(v):
    d_p = v["particleDiameter"]
    eps = v["voidage"]
    mu = v["viscosity"]
    rho = v["density"]
    Q = v["rate"]
    one = 1.0 - eps
    eps3 = eps ** 3
    kKC = d_p * d_p * eps3 / (180.0 * one * one)
    kErgun = d_p * d_p * eps3 / (150.0 * one * one)
    beta = 1.75 * one / (eps3 * d_p)
    A1 = 150.0 * mu * one * one / (eps3 * d_p * d_p)
    A2 = 1.75 * rho * one / (eps3 * d_p)
    geom = v.get("geometry", "radial")
    if geom == "linear":
        vs = Q / v["area"]
        dpVisc = A1 * vs * v["length"]
        dpInert = A2 * vs * vs * v["length"]
        vel = vs
    else:
        ri = v["innerRadius"]
        ro = v["outerRadius"]
        h = v["height"]
        c = Q / (2.0 * math.pi * h)
        dpVisc = A1 * c * math.log(ro / ri)
        dpInert = A2 * c * c * (1.0 / ri - 1.0 / ro)
        vel = Q / (2.0 * math.pi * ri * h)
    re_ = rho * vel * d_p / mu
    return dict(geometry=geom, kKC=kKC, kErgun=kErgun, beta=beta,
                velocity=vel, reynolds=re_, dpVisc=dpVisc, dpInert=dpInert,
                dp=dpVisc + dpInert)


def run(text, tag, expect_zero=True):
    path = os.path.join(TMP, tag + ".dict")
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(text)
    r = subprocess.run([EXE, path], capture_output=True, text=True, cwd=TMP)
    out = r.stdout + r.stderr
    if expect_zero and r.returncode != 0:
        raise SystemExit("%s: run failed rc=%d\n%s" % (tag, r.returncode,
                                                     out[-1200:]))
    return out, r.returncode


ROW = re.compile(
    r"gravelPack (\w+) geom (\w+) kKC (" + NUM + r") kErgun (" + NUM
    + r") beta (" + NUM + r") v (" + NUM + r") re (" + NUM
    + r") dpVisc (" + NUM + r") dpInert (" + NUM + r") dp (" + NUM
    + r")\s*$")


def parse_rows(out):
    rows = {}
    for line in out.splitlines():
        m = ROW.search(line)
        if not m:
            continue
        rows[m.group(1)] = dict(
            geometry=m.group(2), kKC=float(m.group(3)),
            kErgun=float(m.group(4)), beta=float(m.group(5)),
            velocity=float(m.group(6)), reynolds=float(m.group(7)),
            dpVisc=float(m.group(8)), dpInert=float(m.group(9)),
            dp=float(m.group(10)))
    return rows


text = open(CASE, encoding="utf-8").read()
entries = parse_entries(text, "gravelPacks")
out, _ = run(text, "gravelPack_case")
rows = parse_rows(out)

check(len(entries) == 7, "case declares 7 gravel packs (got %d)"
      % len(entries))
check(set(rows) == set(entries), "one gravelPack row per declared entry")

print("Part A: independent Ergun / Kozeny-Carman re-derivation")
for name, v in entries.items():
    s = solve(v)
    r = rows.get(name)
    if r is None:
        check(False, "missing gravelPack row for %s" % name)
        continue
    okall = (r["geometry"] == s["geometry"]
             and close(r["kKC"], s["kKC"], 1e-9)
             and close(r["kErgun"], s["kErgun"], 1e-9)
             and close(r["beta"], s["beta"], 1e-9)
             and close(r["velocity"], s["velocity"], 1e-9)
             and close(r["reynolds"], s["reynolds"], 1e-9)
             and close(r["dpVisc"], s["dpVisc"], 1e-9, 1e-300)
             and close(r["dpInert"], s["dpInert"], 1e-9, 1e-300)
             and close(r["dp"], s["dp"], 1e-9, 1e-300))
    check(okall, "%s: row matches the independent Ergun solve" % name)
    check(close(r["dp"], r["dpVisc"] + r["dpInert"], 1e-9, 1e-9),
          "%s: dp = dpVisc + dpInert" % name)
ok("Part A: all %d entries re-derived" % len(entries))

print("Part B: identities and quantitative ordering")
for name, v in entries.items():
    r = rows[name]
    check(close(r["kKC"] / r["kErgun"], 150.0 / 180.0, 1e-9),
          "%s: kKC/kErgun = 5/6" % name)
    if v.get("geometry", "radial") == "linear":
        vs = r["velocity"]
        check(close(r["dpVisc"],
                    v["viscosity"] * vs * v["length"] / r["kErgun"], 1e-9,
                    1e-300), "%s: dpVisc = mu v L / kErgun" % name)
        check(close(r["dpInert"],
                    r["beta"] * v["density"] * vs * vs * v["length"], 1e-9,
                    1e-300), "%s: dpInert = beta rho v^2 L" % name)
        check(close(r["reynolds"],
                    v["density"] * vs * v["particleDiameter"] / v["viscosity"],
                    1e-9), "%s: particle Reynolds" % name)

# rate scaling: viscous linear in Q, inertial quadratic (same annulus)
b, h5 = rows["RadBase"], rows["RadHiQ"]
check(close(h5["dpVisc"], 5.0 * b["dpVisc"], 1e-9),
      "B: 5x rate scales dpVisc by exactly 5")
check(close(h5["dpInert"], 25.0 * b["dpInert"], 1e-9),
      "B: 5x rate scales dpInert by exactly 25")
check(h5["dp"] > b["dp"] and h5["dpInert"] > b["dpInert"],
      "B: higher rate raises the pressure drop")
# wider annulus at the same rate: the packed path is longer, ln(r_o/r_i)
# grows for the viscous term and (1/r_i - 1/r_o) for the inertial term
w = rows["RadWide"]
check(w["dp"] > b["dp"] and w["dpVisc"] > b["dpVisc"]
      and w["dpInert"] > b["dpInert"],
      "B: wider open hole lengthens the packed path (both terms rise)")
check(close(w["dpVisc"], b["dpVisc"] * math.log(3.0) / math.log(2.0), 1e-9),
      "B: dpVisc scales with ln(r_o/r_i)")
check(close(w["dpInert"], b["dpInert"]
            * (1.0 / 0.05 - 1.0 / 0.15) / (1.0 / 0.05 - 1.0 / 0.10), 1e-9),
      "B: dpInert scales with (1/r_i - 1/r_o)")
check(close(w["velocity"],
            entries["RadWide"]["rate"]
            / (2.0 * math.pi * entries["RadWide"]["innerRadius"]
               * entries["RadWide"]["height"]), 1e-9),
      "B: radial velocity is the superficial speed at the inner radius")
# linear vs radial on the same bed cannot be compared directly; check bed
# changes inside the linear arm instead
lb, co, de = rows["LinBase"], rows["Coarse"], rows["Dense"]
check(close(co["kErgun"], 4.0 * lb["kErgun"], 1e-9),
      "B: doubling d_p quadruples kErgun")
check(close(co["beta"], 0.5 * lb["beta"], 1e-9),
      "B: doubling d_p halves beta")
check(co["dp"] < lb["dp"] and co["dpVisc"] < lb["dpVisc"]
      and co["dpInert"] < lb["dpInert"],
      "B: coarser gravel lowers both terms")
check(de["dp"] > lb["dp"] and de["dpVisc"] > lb["dpVisc"]
      and de["dpInert"] > lb["dpInert"],
      "B: denser packing (lower voidage) raises both terms")
check(close(de["beta"] / lb["beta"],
            (0.70 / 0.62) * (0.38 / 0.30) ** 3, 1e-9),
      "B: voidage enters beta as (1-eps)/eps^3")
z = rows["LinZero"]
check(z["dp"] == 0.0 and z["dpVisc"] == 0.0 and z["dpInert"] == 0.0,
      "B: zero rate prices to dp = 0")
check(close(z["kErgun"], lb["kErgun"], 1e-9)
      and close(z["beta"], lb["beta"], 1e-9),
      "B: zero rate still reports the bed k and beta")
ok("Part B complete")

print("Part C: gated twin")
m = re.search(r"\bgravelPacks\s*\{", text)
i0, i1 = find_block(text, m.end() - 1)
without = text[:m.start()] + text[i1 + 1:]
out_wo, _ = run(without, "gravelPack_without")
kept = "".join(ln for ln in out.splitlines(keepends=True)
               if "gravelPack " not in ln)
check(out_wo == kept,
      "C: removing gravelPacks only removes its own report rows")
check("gravelPack " not in out_wo,
      "C: the block-absent twin prints no gravelPack row")
ok("Part C complete")

print("Part D: refusals")
BASE_ENTRY = ("geometry radial; particleDiameter 0.0006; voidage 0.38;"
              " viscosity 0.001; density 1000.0; rate 0.01;"
              " innerRadius 0.05; outerRadius 0.10; height 5.0;")
LIN_ENTRY = ("geometry linear; particleDiameter 0.0006; voidage 0.38;"
             " viscosity 0.001; density 1000.0; rate 0.01;"
             " length 1.0; area 0.01;")


def deck(entry):
    return "gravelPacks { GP { " + entry + " } }\n"


def refuse(tag, entry, needle):
    out_b, rc_b = run(deck(entry), tag, expect_zero=False)
    check(rc_b != 0 and needle in out_b,
          "D: %s refused (%s)" % (tag, needle))
    if not (rc_b != 0 and needle in out_b):
        print("   got rc=%d out=%s" % (rc_b, out_b[-200:]))


refuse("unknown_key", BASE_ENTRY.replace("height 5.0;", "height 5.0; foo 1;"),
       "has an unknown entry 'foo'")
refuse("bad_geom", BASE_ENTRY.replace("geometry radial;", "geometry wavy;"),
       "geometry must be radial or linear (got 'wavy')")
refuse("zero_dp", BASE_ENTRY.replace("particleDiameter 0.0006;",
                                     "particleDiameter 0;"),
       "particleDiameter must be positive")
refuse("eps_one", BASE_ENTRY.replace("voidage 0.38;", "voidage 1.0;"),
       "voidage must lie in (0, 1)")
refuse("eps_zero", BASE_ENTRY.replace("voidage 0.38;", "voidage 0.0;"),
       "voidage must lie in (0, 1)")
refuse("mu_zero", BASE_ENTRY.replace("viscosity 0.001;", "viscosity 0;"),
       "viscosity must be positive")
refuse("rho_neg", BASE_ENTRY.replace("density 1000.0;", "density -1;"),
       "density must be positive")
refuse("q_neg", BASE_ENTRY.replace("rate 0.01;", "rate -0.01;"),
       "rate must be non-negative")
refuse("ri_zero", BASE_ENTRY.replace("innerRadius 0.05;",
                                     "innerRadius 0;"),
       "radial geometry needs innerRadius > 0")
refuse("ro_le_ri", BASE_ENTRY.replace("outerRadius 0.10;",
                                      "outerRadius 0.05;"),
       "radial geometry needs outerRadius > innerRadius")
refuse("h_zero", BASE_ENTRY.replace("height 5.0;", "height 0;"),
       "radial geometry needs height > 0")
refuse("radial_lin", BASE_ENTRY + " length 1.0;",
       "radial geometry takes no length or area")
refuse("linear_rad", LIN_ENTRY + " innerRadius 0.05;",
       "linear geometry takes no innerRadius, outerRadius or height")
refuse("len_zero", LIN_ENTRY.replace("length 1.0;", "length 0;"),
       "linear geometry needs length > 0")
refuse("area_zero", LIN_ENTRY.replace("area 0.01;", "area 0;"),
       "linear geometry needs area > 0")
ok("Part D complete")

if FAILS:
    print("\n%d FAILED of %d checks" % (len(FAILS), NCHECK))
    for f in FAILS:
        print("  - " + f)
    raise SystemExit(1)
print("\nALL CHECKS PASSED (%d checks)" % NCHECK)
