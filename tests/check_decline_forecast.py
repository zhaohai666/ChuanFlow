#!/usr/bin/env python3
"""5.509 (DCLARPS): independent verification of the Arps (1945) decline-curve
production forecast.

Every printed `decline` line and every `declinePoint` line is re-derived from
the case declarations alone:

  * Arps law D = Di (q/qi)^b integrated to q(t) = qi (1 + b Di t)^(-1/b)
    (b = 0: qi exp(-Di t); b = 1: qi/(1 + Di t)) and the cumulative
    Np(t) = qi/((1-b) Di) [1 - (q/qi)^(1-b)] (b = 0: (qi-q)/Di;
    b = 1: (qi/Di) ln(qi/q));
  * nominal/effective decline: di = expm1(-b ln(1-de))/(b period)
    (b = 0: -ln(1-de)/period) and De = -expm1(-ln1p(b Di P)/b)
    (b = 0: -expm1(-Di P));
  * terminal (modified-hyperbolic) switch: t_switch = (Di/Dmin - 1)/(b Di),
    q_switch = qi (1 + b Di t_switch)^(-1/b), Np_switch = Np(t_switch), and
    the exponential tail q = q_switch exp(-Dmin (t - t_switch)),
    Np = Np_switch + (q_switch - q)/Dmin; the switch is active only when
    b > 0 and Dmin > 0 (the b = 0 decline is the constant Di);
  * economic limit: on the Arps arm t = expm1(b ln(qi/qLimit))/(b Di)
    (b = 0: ln(qi/qLimit)/Di), or on the terminal arm
    t = t_switch + ln(q_switch/qLimit)/Dmin when qLimit < q_switch;
  * ultimate recovery: Np_switch + q_switch/Dmin (terminal), qi/((1-b) Di)
    (b < 1 no terminal), divergent for b >= 1 without terminal.

Independent cross-checks beyond the closed-form re-derivation:
  * the cumulative is re-integrated by composite Simpson quadrature of the
    printed rate law from t = 0 (and from t_switch on the terminal tail);
  * the printed nominal decline is compared with the central difference
    -q'(t)/q(t) of the closed-form rate;
  * exponential log-linearity ln q(t2) - ln q(t1) = -Di (t2 - t1) and
    harmonic 1/q linearity 1/q(t2) - 1/q(t1) = Di (t2 - t1);
  * continuity of q at t_switch and D(t_switch^-) = Dmin;
  * the economic-limit time brackets the crossing q(tLimit) = qLimit;
  * remaining-reserve identity ultimate - Np(t) = qi/((1-b) Di)
    (q(t)/qi)^(1-b) on the finite non-terminal arm;
  * stripping the declineCurves block leaves every other output line
    byte-identical (gated twin);
  * eighteen loud refusals (bad qi/b/di/de/period/dmin/qLimit/times,
    both or neither of di/de, dmin >= di, qLimit >= qi, unknown entry,
    missing required key).

usage: check_decline_forecast.py <pointExe> <case.dict>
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
    """Return (start, end) character span of `key { ... }` including braces."""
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


def time_list(src):
    m = re.search(r"\btimes\s*\(([^)]*)\)", src)
    if not m:
        return []
    return [float(x) for x in m.group(1).split()]


def strip_comments(src):
    return re.sub(r"//[^\n]*|#[^\n]*", "", src)


text = strip_comments(open(CASE).read())
body = block_body(text, "declineCurves")
if body is None:
    raise SystemExit("case has no declineCurves{} block")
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
    if tok[0] == "decline":
        name = tok[1]
        d = {}
        rest = tok[2:]
        for a, b in zip(rest[0::2], rest[1::2]):
            try:
                d[a] = float(b)
            except ValueError:
                d[a] = b
        got[name] = d
    elif tok[0] == "declinePoint":
        name = tok[1]
        d = {}
        rest = tok[2:]
        for a, b in zip(rest[0::2], rest[1::2]):
            d[a] = float(b)
        got_points.setdefault(name, []).append(d)

check("all decline arms printed", len(got) == len(arm_bodies),
      f"got {len(got)} want {len(arm_bodies)}")
check("no extra decline points", set(got_points) <= set(arm_bodies))

# ------------------------------------------------------- independent model
def p_rate(qi, b, di, t):
    if b == 0.0:
        return qi * math.exp(-di * t)
    return qi * math.exp(-math.log1p(b * di * t) / b)


def p_cum(qi, b, di, t):
    if b == 0.0:
        return qi * (-math.expm1(-di * t)) / di
    if b == 1.0:
        return qi / di * math.log1p(di * t)
    log_ratio = -math.log1p(b * di * t) / b
    return qi / ((1.0 - b) * di) * (-math.expm1((1.0 - b) * log_ratio))


def p_decline(qi, b, di, t):
    if b == 0.0:
        return di
    return di / (1.0 + b * di * t)


def simpson(f, a, bb, n=4096):
    if n % 2:
        n += 1
    h = (bb - a) / n
    s = f(a) + f(bb)
    for i in range(1, n):
        s += (4.0 if i % 2 else 2.0) * f(a + i * h)
    return s * h / 3.0


def derive(arm):
    qi = scalar(arm, "qi")
    b = scalar(arm, "b")
    if has_key(arm, "di"):
        di = scalar(arm, "di")
        de = 0.0
    else:
        de = scalar(arm, "de")
        period = scalar(arm, "period")
        di = (-math.log1p(-de) / period) if b == 0.0 else \
            math.expm1(-b * math.log1p(-de)) / (b * period)
    period = scalar(arm, "period", 0.0)
    dmin = scalar(arm, "dmin", 0.0)
    qlim = scalar(arm, "qLimit", 0.0)
    typ = "exponential" if b == 0.0 else ("harmonic" if b == 1.0
                                          else "hyperbolic")
    eff = 0.0
    if period > 0.0:
        eff = (-math.expm1(-di * period)) if b == 0.0 else \
            (-math.expm1(-math.log1p(b * di * period) / b))
    terminal = (dmin > 0.0) and (b > 0.0)
    t_sw = q_sw = np_sw = 0.0
    if terminal:
        t_sw = (di / dmin - 1.0) / (b * di)
        q_sw = p_rate(qi, b, di, t_sw)
        np_sw = p_cum(qi, b, di, t_sw)
        finite = True
        ultimate = np_sw + q_sw / dmin
    elif b < 1.0:
        finite = True
        ultimate = qi / ((1.0 - b) * di)
    else:
        finite = False
        ultimate = 0.0
    limit = qlim > 0.0
    t_lim = np_lim = 0.0
    if limit:
        if terminal and qlim < q_sw:
            t_lim = t_sw + math.log(q_sw / qlim) / dmin
            np_lim = np_sw + (q_sw - qlim) / dmin
        else:
            if b == 0.0:
                t_lim = math.log(qi / qlim) / di
            else:
                t_lim = math.expm1(b * math.log(qi / qlim)) / (b * di)
            np_lim = p_cum(qi, b, di, t_lim)
    return dict(qi=qi, b=b, di=di, de=de, period=period, dmin=dmin,
                qlim=qlim, typ=typ, eff=eff, terminal=terminal,
                t_sw=t_sw, q_sw=q_sw, np_sw=np_sw, finite=finite,
                ultimate=ultimate, limit=limit, t_lim=t_lim,
                np_lim=np_lim)


def point_at(m, t):
    if m["terminal"] and t > m["t_sw"]:
        q = m["q_sw"] * math.exp(-m["dmin"] * (t - m["t_sw"]))
        np_ = m["np_sw"] + (m["q_sw"] - q) / m["dmin"]
        d = m["dmin"]
        return q, np_, d
    return (p_rate(m["qi"], m["b"], m["di"], t),
            p_cum(m["qi"], m["b"], m["di"], t),
            p_decline(m["qi"], m["b"], m["di"], t))


models = {}
for name in top_names(body):
    arm = arm_bodies[name]
    m = derive(arm)
    models[name] = m
    g = got.get(name)
    check(f"{name}: main line printed", g is not None)
    if g is None:
        continue
    check(f"{name}: type", g.get("type") == m["typ"],
          f"got {g.get('type')} want {m['typ']}")
    cnum(f"{name}: qi", g["qi"], m["qi"])
    cnum(f"{name}: b", g["b"], m["b"])
    cnum(f"{name}: di", g["di"], m["di"])
    cnum(f"{name}: de", g["de"], m["de"])
    cnum(f"{name}: period", g["period"], m["period"])
    cnum(f"{name}: dmin", g["dmin"], m["dmin"])
    cnum(f"{name}: qLimit", g["qLimit"], m["qlim"])
    cnum(f"{name}: effective decline", g["eff"], m["eff"])
    check(f"{name}: terminal flag", g["terminal"] == (1.0 if m["terminal"]
                                                       else 0.0))
    cnum(f"{name}: tSwitch", g["tSwitch"], m["t_sw"])
    cnum(f"{name}: qSwitch", g["qSwitch"], m["q_sw"])
    cnum(f"{name}: npSwitch", g["npSwitch"], m["np_sw"])
    check(f"{name}: finite flag", g["finite"] == (1.0 if m["finite"] else 0.0))
    cnum(f"{name}: ultimate", g["ultimate"], m["ultimate"])
    check(f"{name}: limit flag", g["limit"] == (1.0 if m["limit"] else 0.0))
    cnum(f"{name}: tLimit", g["tLimit"], m["t_lim"])
    cnum(f"{name}: npLimit", g["npLimit"], m["np_lim"])

    times = time_list(arm)
    pl = got_points.get(name, [])
    check(f"{name}: point count", len(pl) == len(times),
          f"got {len(pl)} want {len(times)}")
    if len(pl) != len(times):
        continue
    for t, p in zip(times, pl):
        cnum(f"{name}: point t", p["t"], t)
        q, np_, d = point_at(m, t)
        cnum(f"{name}: t={t} rate", p["q"], q)
        cnum(f"{name}: t={t} cumulative", p["np"], np_)
        cnum(f"{name}: t={t} decline", p["d"], d)

        # independent Simpson re-integration of the printed rate law
        dt = 0.05 * min(1.0, max(t, 1e-6)) if t > 0 else 0.0
        if t > 0:
            if m["terminal"] and t > m["t_sw"]:
                a = m["t_sw"]
                ref = m["np_sw"] + simpson(
                    lambda s: m["q_sw"] * math.exp(-m["dmin"] * s),
                    0.0, t - a, 4096)
            else:
                ref = simpson(
                    lambda s: p_rate(m["qi"], m["b"], m["di"], s),
                    0.0, t, 4096)
            check(f"{name}: t={t} Simpson cumulative",
                  near(p["np"], ref, 2e-7, 1e-7),
                  f"printed {p['np']} simpson {ref}")

        # central difference of the rate: -q'/q == printed D
        if t > 0:
            h = 1e-6 * max(1.0, t)
            qm = point_at(m, max(0.0, t - h))[0]
            qp = point_at(m, t + h)[0]
            if not (m["terminal"] and abs(t - m["t_sw"]) < 2 * h):
                dnum = -(qp - qm) / (2.0 * h) / p["q"]
                check(f"{name}: t={t} -q'/q == D",
                      near(dnum, p["d"], 2e-5, 1e-8),
                      f"central {dnum} printed {p['d']}")

    # monotonicity over the declared times (in ascending order)
    order = sorted(zip(times, pl), key=lambda z: z[0])
    for (t1, p1), (t2, p2) in zip(order, order[1:]):
        if t2 > t1:
            check(f"{name}: rate decreasing {t1}->{t2}", p2["q"] < p1["q"],
                  f"{p1['q']} -> {p2['q']}")
            check(f"{name}: cumulative increasing {t1}->{t2}",
                  p2["np"] > p1["np"])
            check(f"{name}: decline non-increasing {t1}->{t2}",
                  p2["d"] <= p1["d"] + 1e-12)

    # terminal switch: continuity and marginal decline
    if m["terminal"]:
        t_sw = m["t_sw"]
        h = 1e-7 * max(1.0, t_sw)
        q_before = p_rate(m["qi"], m["b"], m["di"], t_sw - h)
        q_after = m["q_sw"]
        check(f"{name}: q continuous at switch",
              near(q_before, q_after, 2e-6, 1e-9),
              f"{q_before} vs {q_after}")
        d_before = p_decline(m["qi"], m["b"], m["di"], t_sw)
        cnum(f"{name}: D(tSwitch) == dmin", d_before, m["dmin"], 1e-9)
        np_before = p_cum(m["qi"], m["b"], m["di"], t_sw)
        cnum(f"{name}: Np continuous at switch", np_before, m["np_sw"],
             1e-9)

    # economic limit brackets the crossing
    if m["limit"]:
        tl = m["t_lim"]
        q_at_limit = point_at(m, tl)[0]
        cnum(f"{name}: q(tLimit) == qLimit", q_at_limit, m["qlim"], 1e-8)
        tap = min(tl + 1e-3 * max(1.0, tl), tl + 0.5 * max(tl, 1e-3))
        if tl > 0:
            q_below = point_at(m, tap)[0]
            check(f"{name}: rate below qLimit after tLimit",
                  q_below < m["qlim"], f"{q_below} vs {m['qlim']}")
            q_above = point_at(m, max(0.0, tl - 1e-3 * max(1.0, tl)))[0]
            check(f"{name}: rate above qLimit before tLimit",
                  q_above > m["qlim"], f"{q_above} vs {m['qlim']}")
        # terminal-limit arm really sits on the exponential tail
        if m["terminal"] and m["qlim"] < m["q_sw"]:
            check(f"{name}: limit on terminal tail", tl > m["t_sw"])
            check(f"{name}: terminal-tail npLimit",
                  near(m["np_lim"], m["np_sw"] + (m["q_sw"] - m["qlim"])
                       / m["dmin"], 1e-10))
        else:
            if m["terminal"]:
                check(f"{name}: limit before switch", tl <= m["t_sw"] + 1e-12)

    # finite non-terminal remaining-reserve identity at every point
    if m["finite"] and not m["terminal"] and m["b"] < 1.0:
        for p in pl:
            rem = m["qi"] / ((1.0 - m["b"]) * m["di"]) * \
                (p["q"] / m["qi"]) ** (1.0 - m["b"])
            cnum(f"{name}: remaining reserves identity t={p['t']}",
                 m["ultimate"] - p["np"], rem, 1e-9, 1e-9)

# explicit type / family anchors
if "Expo" in models:
    m = models["Expo"]
    check("Expo: exponential type", m["typ"] == "exponential")
    check("Expo: terminal off for b=0 despite dmin",
          not m["terminal"] and got["Expo"]["terminal"] == 0.0)
    orders = sorted((p["t"], p["q"]) for p in got_points["Expo"])
    for (t1, q1), (t2, q2) in zip(orders, orders[1:]):
        cnum("Expo: log-linearity", math.log(q2) - math.log(q1),
             -m["di"] * (t2 - t1), 1e-9, 1e-9)
if "Harm" in models:
    m = models["Harm"]
    check("Harm: harmonic type", m["typ"] == "harmonic")
    orders = sorted((p["t"], p["q"]) for p in got_points["Harm"])
    for (t1, q1), (t2, q2) in zip(orders, orders[1:]):
        cnum("Harm: 1/q linearity", 1.0 / q2 - 1.0 / q1,
             m["di"] * (t2 - t1) / m["qi"], 1e-9, 1e-9)
if "HarmInf" in models:
    m = models["HarmInf"]
    check("HarmInf: divergent ultimate flagged",
          not m["finite"] and got["HarmInf"]["finite"] == 0.0
          and m["ultimate"] == 0.0)
if "HighB" in models:
    m = models["HighB"]
    check("HighB: b=2 finite only through terminal decline",
          m["terminal"] and m["finite"] and m["typ"] == "hyperbolic")
    check("HighB: ultimate above npLimit",
          got["HighB"]["ultimate"] > got["HighB"]["npLimit"])
if "Eff" in models:
    m = models["Eff"]
    cnum("Eff: effective round trip", m["eff"], m["de"], 1e-10)
    cnum("Eff: di from effective decline", got["Eff"]["di"],
         math.expm1(-m["b"] * math.log1p(-m["de"])) / (m["b"] * m["period"]),
         1e-9)
    check("Eff: effective in (0,1)", 0.0 < m["eff"] < 1.0)
if "NoLimit" in models:
    check("NoLimit: limit off", got["NoLimit"]["limit"] == 0.0
          and got["NoLimit"]["tLimit"] == 0.0
          and got["NoLimit"]["npLimit"] == 0.0)

# ------------------------------------------------------- gated twin
span = block_span(text, "declineCurves")
stripped = text[:span[0]] + text[span[1]:]
with tempfile.TemporaryDirectory() as tmp:
    twin_path = os.path.join(tmp, "twin.dict")
    open(twin_path, "w").write(stripped)
    tw = subprocess.run([POINT_EXE, twin_path], capture_output=True, text=True)
    check("twin runs", tw.returncode == 0)
    orig_other = [ln for ln in proc.stdout.splitlines()
                  if ln.replace("[chflow]", "").split()[:1]
                  not in (["decline"], ["declinePoint"])]
    check("gated twin byte-identical",
          orig_other == tw.stdout.splitlines(),
          f"orig {len(orig_other)} lines, twin {len(tw.stdout.splitlines())}")

# ------------------------------------------------------- refusals
base = """declineCurves
{
    A
    {
        qi 120.0; b 0.9; di 0.85;
        dmin 0.08; qLimit 5.0;
        times (0.0 1.0 2.0);
    }
}
"""
rejections = [
    ("zero qi", base.replace("qi 120.0;", "qi 0.0;", 1),
     "qi must be positive and finite"),
    ("negative qi", base.replace("qi 120.0;", "qi -5.0;", 1),
     "qi must be positive and finite"),
    ("negative b", base.replace("b 0.9;", "b -0.1;", 1),
     "b must be non-negative and finite"),
    ("both di and de",
     base.replace("di 0.85;", "di 0.85; de 0.2; period 1.0;", 1),
     "declare exactly one of di (nominal) or de (effective)"),
    ("neither di nor de", base.replace("di 0.85;", "", 1),
     "declare exactly one of di (nominal) or de (effective)"),
    ("zero di", base.replace("di 0.85;", "di 0.0;", 1),
     "di must be positive and finite"),
    ("negative di", base.replace("di 0.85;", "di -0.3;", 1),
     "di must be positive and finite"),
    ("de = 1",
     base.replace("di 0.85;", "de 1.0; period 1.0;", 1),
     "de must sit strictly between 0 and 1"),
    ("de = 0",
     base.replace("di 0.85;", "de 0.0; period 1.0;", 1),
     "de must sit strictly between 0 and 1"),
    ("de without period",
     base.replace("di 0.85;", "de 0.2;", 1),
     "de requires a positive finite period"),
    ("de with zero period",
     base.replace("di 0.85;", "de 0.2; period 0.0;", 1),
     "de requires a positive finite period"),
    ("negative dmin", base.replace("dmin 0.08;", "dmin -0.02;", 1),
     "dmin must be non-negative and finite"),
    ("dmin at or above di", base.replace("dmin 0.08;", "dmin 0.9;", 1),
     "dmin must sit below di"),
    ("zero qLimit", base.replace("qLimit 5.0;", "qLimit 0.0;", 1),
     "qLimit must be positive and finite"),
    ("negative qLimit", base.replace("qLimit 5.0;", "qLimit -1.0;", 1),
     "qLimit must be positive and finite"),
    ("qLimit above qi", base.replace("qLimit 5.0;", "qLimit 200.0;", 1),
     "qLimit must sit below qi"),
    ("negative time",
     base.replace("times (0.0 1.0 2.0);", "times (0.0 -1.0 2.0);", 1),
     "times must be non-negative and finite"),
    ("unknown entry",
     base.replace("qi 120.0;", "qi 120.0; foobar 3.0;", 1),
     "decline 'A' has an unknown entry 'foobar'"),
    ("missing qi", base.replace("qi 120.0;", "", 1),
     "missing required key 'qi'"),
    ("missing b", base.replace("b 0.9;", "", 1),
     "missing required key 'b'"),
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
    raise SystemExit(f"declineForecast FAILED ({len(fails)}): {fails[:12]}")
print(f"declineForecast OK: {NCHECK[0]} checks passed")
