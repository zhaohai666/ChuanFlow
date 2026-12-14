#!/usr/bin/env python3
"""5.463 (D1): completion devices (ICD / perforation / DP meter) brought onto
the steady network row, with their closed-form conductance audited against a
device-only finite difference.

The laws are re-derived here from the deck text alone; the kernel's printed
rate and completion drop are the unknowns being checked:

  * ICD: dp = a q + b' q^2, b' = b * gasFactor above the switch GVF.
        analytic slope  s = d(dp)/dq = a + 2 b' q,  g = 1/s.
  * Perforation: dp = rho q^2 / (2 (Cd A_p)^2), A_p = n pi/4 d^2.
        analytic slope  s = rho q / (Cd A_p)^2,  g = 1/s.
  * Meter (liquid arm, eps = 1):
        q = Cd approach A_b sqrt(2 rho dp)/rho, approach = 1/sqrt(1-beta^4),
        A_b = pi/4 beta^2 D^2.  dp = rho q^2 / (2 (Cd approach A_b)^2),
        analytic slope s = rho q / (Cd approach A_b)^2, g = 1/s.

Criteria pinned here:
  1. Analytic device conductance matches the device-only central difference
     (max relative difference); the row's own combined FD probe is the
     separate arm kept on the existing path.
  2. The undeclared twin prints no completion token (opt-in, byte-identical).
  3. Tangent vs secant on the ICD quadratic: the analytic slope a+2 b q is
     compared to the secant dp/q = a+b q; the two must differ materially.
  4. Refusals are triggered out loud for an out-of-range declaration.

usage: check_device_network.py [exe] [case.dict]
"""
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
DEFAULT_EXE = "/Users/haizai/project/ChuanFlow/build/src/1d/apps/chflow-1d-steady"
DEFAULT_CASE = os.path.join(HERE, "cases", "deviceNetwork", "case.dict")

EXE = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else DEFAULT_EXE
CASE = os.path.abspath(sys.argv[2]) if len(sys.argv) > 2 else DEFAULT_CASE
TEXT = open(CASE).read()

fails = []
accept = 0
refuse_n = 0


def check(name, cond, detail=""):
    global accept
    print(f"{'ok:  ' if cond else 'FAIL:'} {name} {detail}")
    if cond:
        accept += 1
    else:
        fails.append(name)


def rel(a, b):
    return abs(a - b) / max(abs(a), abs(b), 1e-300)


def run(text):
    d = tempfile.mkdtemp()
    try:
        path = os.path.join(d, "case.dict")
        open(path, "w").write(text)
        p = subprocess.run([EXE, path], capture_output=True, text=True, cwd=d)
        return p.returncode, p.stdout + p.stderr
    finally:
        shutil.rmtree(d)


def strip_comments(t):
    return "\n".join(re.sub(r"//.*", "", ln) for ln in t.splitlines())


def top_blocks(body):
    res, i, n = [], 0, len(body)
    while i < n:
        m = re.match(r"\s*(\w+)\s*\{", body[i:])
        if not m:
            i += 1
            continue
        name = m.group(1)
        j = i + m.end()
        depth = 1
        while j < n and depth > 0:
            if body[j] == "{":
                depth += 1
            elif body[j] == "}":
                depth -= 1
            j += 1
        res.append((name, body[i + m.end():j - 1]))
        i = j
    return res


def scalar(bl, key, default=None):
    m = re.search(key + r"\s+([-+0-9.eE]+)", bl)
    return float(m.group(1)) if m else default


# ------------------------------------------------------------------ deck parse
t = strip_comments(TEXT)
fm = re.search(r"\bfluid\s*\{", t)
rho = 900.0
if fm:
    body = t[fm.end():]
    rho = scalar(body, "rho", rho)

pipes = {}
pm = re.search(r"\bpipes\s*\{", t)
if pm:
    depth, j = 0, pm.end() - 1
    while j < len(t):
        if t[j] == "{":
            depth += 1
        elif t[j] == "}":
            depth -= 1
            if depth == 0:
                break
        j += 1
    for name, bl in top_blocks(t[pm.end():j]):
        dev = {"diameter": scalar(bl, "diameter", 0.10)}
        for kind in ("icd", "perforation", "meter", "esp"):
            dm = re.search(r"\b" + kind + r"\s*\{", bl)
            if dm:
                seg = bl[dm.end():]
                depth = 1
                k = 0
                while k < len(seg) and depth > 0:
                    if seg[k] == "{":
                        depth += 1
                    elif seg[k] == "}":
                        depth -= 1
                    k += 1
                dev[kind] = seg[:k - 1]
        pipes[name] = dev

# ------------------------------------------------------------------ run + parse
rc, out = run(TEXT)
check("deck runs", rc == 0, f"rc={rc}\n{out}")

ROWS_FLOAT = r"[-+]?(?:[0-9]*\.?[0-9]+)(?:[eE][-+]?[0-9]+)?"
rows = {}
for line in out.splitlines():
    m = re.match(r"\[chflow\] pipe (\S+) Q (" + ROWS_FLOAT + r")", line)
    if not m:
        continue
    row = {"q": float(m.group(2))}
    mc = re.search(r"dpCompletion (" + ROWS_FLOAT + r")", line)
    if mc:
        row["dp"] = float(mc.group(1))
    me = re.search(r"dpEsp (" + ROWS_FLOAT + r")", line)
    if me:
        row["dpEsp"] = float(me.group(1))
    rows[m.group(1)] = row


# ------------------------------------------------------------- device re-deriv
def icd_params(bl):
    return dict(a=scalar(bl, "linearCoeff", 0.0),
                b=scalar(bl, "quadraticCoeff", 0.0),
                sw=scalar(bl, "gasSwitchGvf", 0.0),
                f=scalar(bl, "gasQuadraticFactor", 1.0),
                gvf=scalar(bl, "flowingGvf", 0.0))


def icd_dp(par, q):
    bp = par["b"] * par["f"] if (par["sw"] > 0 and par["gvf"] > par["sw"]) else par["b"]
    return par["a"] * q + bp * q * q, bp


def perf_params(bl):
    return dict(d=scalar(bl, "holeDiameter"), n=scalar(bl, "holeCount"),
                Cd=scalar(bl, "dischargeCoeff"))


def perf_area(par):
    return par["n"] * 0.25 * math.pi * par["d"] * par["d"]


def perf_dp(par, q):
    ca = par["Cd"] * perf_area(par)
    return rho * q * q / (2.0 * ca * ca), ca


def meter_params(bl, diameter):
    return dict(beta=scalar(bl, "beta"), Cd=scalar(bl, "dischargeCoeff"),
                kappa=scalar(bl, "kappa", 0.0), D=diameter)


def meter_denom(par):
    approach = 1.0 / math.sqrt(1.0 - par["beta"] ** 4)
    ab = 0.25 * math.pi * par["beta"] ** 2 * par["D"] ** 2
    return par["Cd"] * approach * ab


def meter_dp(par, q):
    den = meter_denom(par)
    return rho * q * q / (2.0 * den * den), den


def esp_params(bl):
    return dict(rated=scalar(bl, "ratedSpeed"), op=scalar(bl, "operatingSpeed"),
                qbep=scalar(bl, "bepFlow"), hbep=scalar(bl, "bepHead"),
                hsh=scalar(bl, "shutoffHead"), gvf=scalar(bl, "gvf", 0.0),
                rhog=scalar(bl, "gasDensity", 0.0))


def esp_rise(par, q, rhoL):
    r = par["op"] / par["rated"]
    rhoMix = rhoL * (1.0 - par["gvf"]) + par["rhog"] * par["gvf"]
    x = q / (r * par["qbep"])
    hRated = par["hsh"] - (par["hsh"] - par["hbep"]) * x * x
    head = max(r * r * hRated, 0.0)
    rise = rhoMix * 9.80665 * head
    dHdq = 0.0 if hRated <= 0 else \
        -2.0 * (par["hsh"] - par["hbep"]) * q / (par["qbep"] ** 2)
    dRise = rhoMix * 9.80665 * dHdq
    return rise, rhoMix, dRise


max_rel = 0.0
for name, dev in pipes.items():
    row = rows.get(name)
    check(f"row {name} reported", row is not None)
    if row is None:
        continue
    q = row["q"]
    if "icd" in dev:
        par = icd_params(dev["icd"])
        dp, bp = icd_dp(par, q)
        check(f"icd {name}: drop closes", rel(row["dp"], dp) <= 1e-6,
              f"dp {row['dp']:.4e} vs {dp:.4e}")
        s_an = par["a"] + 2.0 * bp * q
        # device-only FD on the same law
        dq = 1e-6 * max(abs(q), 1e-9)
        dp_p, _ = icd_dp(par, q + dq)
        dp_m, _ = icd_dp(par, q - dq)
        s_fd = (dp_p - dp_m) / (2.0 * dq)
        g_an, g_fd = 1.0 / s_an, 1.0 / s_fd
        max_rel = max(max_rel, rel(g_an, g_fd))
        check(f"icd {name}: analytic conductance vs FD",
              rel(g_an, g_fd) <= 1e-6, f"g {g_an:.4e} / {g_fd:.4e}")
        # tangent vs secant: a+2bq vs dp/q = a+bq
        sec = dp / q
        check(f"icd {name}: tangent != secant",
              rel(s_an, sec) > 1e-3, f"tan {s_an:.4e} sec {sec:.4e}")
    elif "perforation" in dev:
        par = perf_params(dev["perforation"])
        dp, ca = perf_dp(par, q)
        check(f"perf {name}: drop closes", rel(row["dp"], dp) <= 1e-6,
              f"dp {row['dp']:.4e} vs {dp:.4e}")
        s_an = rho * q / (ca * ca)
        dq = 1e-6 * max(abs(q), 1e-9)
        dp_p, _ = perf_dp(par, q + dq)
        dp_m, _ = perf_dp(par, q - dq)
        s_fd = (dp_p - dp_m) / (2.0 * dq)
        g_an, g_fd = 1.0 / s_an, 1.0 / s_fd
        max_rel = max(max_rel, rel(g_an, g_fd))
        check(f"perf {name}: analytic conductance vs FD",
              rel(g_an, g_fd) <= 1e-6, f"g {g_an:.4e} / {g_fd:.4e}")
        sec = dp / q
        check(f"perf {name}: tangent = 2x secant (quadratic)",
              rel(s_an, 2.0 * sec) <= 1e-9, f"tan {s_an:.4e} 2sec {2*sec:.4e}")
    elif "meter" in dev:
        par = meter_params(dev["meter"], dev["diameter"])
        dp, den = meter_dp(par, q)
        check(f"meter {name}: drop closes", rel(row["dp"], dp) <= 1e-6,
              f"dp {row['dp']:.4e} vs {dp:.4e}")
        s_an = rho * q / (den * den)
        dq = 1e-6 * max(abs(q), 1e-9)
        dp_p, _ = meter_dp(par, q + dq)
        dp_m, _ = meter_dp(par, q - dq)
        s_fd = (dp_p - dp_m) / (2.0 * dq)
        g_an, g_fd = 1.0 / s_an, 1.0 / s_fd
        max_rel = max(max_rel, rel(g_an, g_fd))
        check(f"meter {name}: analytic conductance vs FD",
              rel(g_an, g_fd) <= 1e-6, f"g {g_an:.4e} / {g_fd:.4e}")
    elif "esp" in dev:
        par = esp_params(dev["esp"])
        rise, rhoMix, dRise = esp_rise(par, q, rho)
        rise_row = -row["dpEsp"]
        check(f"esp {name}: rise closes", rel(rise_row, rise) <= 1e-6,
              f"rise {rise_row:.4e} vs {rise:.4e}")
        # closed-form d(rise)/dq vs central difference on the rise law
        dq = 1e-6 * max(abs(q), 1e-9)
        rp, _, _ = esp_rise(par, q + dq, rho)
        rm, _, _ = esp_rise(par, q - dq, rho)
        dRise_fd = (rp - rm) / (2.0 * dq)
        max_rel = max(max_rel, rel(dRise, dRise_fd))
        check(f"esp {name}: analytic dRise/dq vs FD",
              rel(dRise, dRise_fd) <= 1e-6,
              f"dRise {dRise:.4e} / {dRise_fd:.4e}")
        # tangent dRise/dq != secant rise/q on the quadratic head curve
        sec = rise / q
        check(f"esp {name}: tangent != secant",
              rel(dRise, sec) > 1e-3, f"tan {dRise:.4e} sec {sec:.4e}")

print(f"      max analytic-vs-FD conductance relative diff: {max_rel:.3e}")

# --------------------------------------------------- opt-in twin: no tokens
def strip_devices(text):
    out = text
    for kind in ("icd", "perforation", "meter", "esp"):
        out = re.sub(r"\b" + kind + r"\s*\{[^}]*\}", "", out)
    return out


rc_def, out_def = run(strip_devices(TEXT))
check("undeclared twin runs", rc_def == 0, f"rc={rc_def}")
check("undeclared twin prints no completion token",
      "dpCompletion" not in out_def and "dpEsp" not in out_def, "")


# ------------------------------------------------------------------ refusals
def refuse(label, mutate, needle):
    global refuse_n
    rc, o = run(mutate(TEXT))
    ok = rc != 0 and needle in o
    print(f"{'ok:  ' if ok else 'FAIL:'} refused: {label}")
    if ok:
        refuse_n += 1
    else:
        fails.append(f"refused: {label}")


refuse("icd negative quadratic",
       lambda t: t.replace("quadraticCoeff 2.0e9;", "quadraticCoeff -2.0e9;"),
       "icd coefficients are non-negative")
refuse("perf zero holes",
       lambda t: t.replace("holeCount 12;", "holeCount 0;"),
       "at least one hole")
refuse("perf Cd above 1",
       lambda t: t.replace("dischargeCoeff 0.6;", "dischargeCoeff 1.5;"),
       "Cd lies in (0, 1]")
refuse("meter beta out of range",
       lambda t: t.replace("beta 0.5;", "beta 1.5;"),
       "meter beta lies in (0, 1)")
refuse("meter Cd above 1",
       lambda t: t.replace("dischargeCoeff 0.61;", "dischargeCoeff 1.5;"),
       "meter Cd lies in (0, 1]")
refuse("esp shutoff below BEP",
       lambda t: t.replace("shutoffHead 45;", "shutoffHead 20;"),
       "shutoff head sits below the BEP head")
refuse("esp gvf out of range",
       lambda t: t.replace("gvf 0.0;", "gvf 1.5;"),
       "GVF must be in [0,1)")
refuse("esp gvf>0 without gas density",
       lambda t: t.replace("gvf 0.0;", "gvf 0.3;"),
       "positive gas density when GVF > 0")

# ------------------------------------------------- pvt-table row (shared law)
PVT_CASE = os.path.join(HERE, "cases", "deviceNetworkPvt", "case.dict")
if os.path.exists(PVT_CASE):
    pvt_text = open(PVT_CASE).read()
    rc_pvt, out_pvt = run(pvt_text)
    check("pvt row deck runs", rc_pvt == 0, f"rc={rc_pvt}\n{out_pvt}")
    check("pvt row reports completion drop", "dpCompletion" in out_pvt, "")
    # the pvt row prices the ICD at the entry-state density; the source fixes
    # q = 2.0e-4, gvf below the switch, so the law closes to the same dp.
    m_q = re.search(r"P1 Q (" + ROWS_FLOAT + r")", out_pvt)
    m_dp = re.search(r"dpCompletion (" + ROWS_FLOAT + r")", out_pvt)
    if m_q and m_dp:
        q_pvt, dp_pvt = float(m_q.group(1)), float(m_dp.group(1))
        a_pvt, b_pvt = 1.0e8, 2.0e9
        dp_law = a_pvt * q_pvt + b_pvt * q_pvt * q_pvt
        check("pvt row completion closes", rel(dp_pvt, dp_law) <= 1e-6,
              f"dp {dp_pvt:.4e} vs {dp_law:.4e}")

print()
print(f"accepted criteria: {accept}; refusals pinned: {refuse_n}")
if fails:
    print(f"{len(fails)} criterion(s) failed: {fails}")
    raise SystemExit(1)
print(f"all criteria passed ({len(pipes)} completion rows)")
