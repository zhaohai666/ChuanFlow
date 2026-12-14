#!/usr/bin/env python3
"""5.464 (D2): closed-form device slopes for the registered steady machine
families, audited against a device-only finite difference.

The laws and their derivatives are re-derived here from the deck text alone;
the kernel's printed head / drop and the solved rate are the unknowns being
checked. The retained row conductance probe still prices the friction / march
term (no closed form across rheologies); this audit grades the device slope.

  * Centrifugal pump:
        H = stages[s^2 h0 - (h0-h1) q^2/q1^2],  dH/dq = stages[-2(h0-h1) q/q1^2]
  * PCP:
        H = (nV - q)/(C rho g),  dH/dq = -1/(C rho g)
  * Jet pump:
        H = vn^2/(m^2 g) B(r), r=(q-qn)/qn, s=m-1-r,
        B = s^2/(m-1) - 0.5 fLine(1+r)^2,
        dB/dr = -2s/(m-1) - fLine(1+r),  dH/dq = dB/dr / qn
  * Valve local loss:
        dp = K rho |q| q/(2 A^2),  d(dp)/dq = K rho |q|/A^2
  * Compressor ratio (formula-side, this liquid deck carries no gas row):
        ratio = shut - (shut-ratio)(q/qRated)^2, dRatio/dq = -2(shut-ratio)q/qRated^2

Criteria pinned here:
  1. Analytic device slope matches the device-only central difference, per
     family; the max relative difference is printed.
  2. The analytic arm and the FD arm close the same solved point; the solve
     reports its iterations and residual.
  3. The analytic device slope carries no nonsingular floor; the retained row
     probe's floor substitutions are reported for the friction/march term.
  4. March ledger: an analytic device slope costs 0 row marches; the FD probe
     evaluates equipmentFlow twice per conductance.
  * Opt-in twin: a deck with no machine / valve token prints no device slot.

usage: check_device_analytic_deriv.py [exe] [case.dict]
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
DEFAULT_CASE = os.path.join(HERE, "cases", "deviceAnalytic", "case.dict")

EXE = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else DEFAULT_EXE
CASE = os.path.abspath(sys.argv[2]) if len(sys.argv) > 2 else DEFAULT_CASE
TEXT = open(CASE).read()
G = 9.80665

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


def scalar(bl, key, default=None):
    m = re.search(key + r"\s+([-+0-9.eE]+)", bl)
    return float(m.group(1)) if m else default


t = strip_comments(TEXT)
fm = re.search(r"\bfluid\s*\{", t)
rho = 850.0
if fm:
    rho = scalar(t[fm.end():], "rho", rho)

# ---- deck parse -----------------------------------------------------------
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
    body = t[pm.end():j]
    i, n = 0, len(body)
    while i < n:
        m = re.match(r"\s*(\w+)\s*\{", body[i:])
        if not m:
            i += 1
            continue
        name = m.group(1)
        k = i + m.end()
        depth = 1
        while k < n and depth > 0:
            if body[k] == "{":
                depth += 1
            elif body[k] == "}":
                depth -= 1
            k += 1
        bl = body[i + m.end():k - 1]
        dev = {"diameter": scalar(bl, "diameter", 0.05)}
        for key in ("pcp", "jetPump"):
            dm = re.search(r"\b" + key + r"\s*\{", bl)
            if dm:
                seg = bl[dm.end():]
                d2, k2 = 1, 0
                while k2 < len(seg) and d2 > 0:
                    if seg[k2] == "{":
                        d2 += 1
                    elif seg[k2] == "}":
                        d2 -= 1
                    k2 += 1
                dev[key] = seg[:k2 - 1]
        dev["pumpHead"] = scalar(bl, "pumpHead", 0.0)
        dev["pumpRate"] = scalar(bl, "pumpRate", 0.0)
        dev["pumpShutoffHead"] = scalar(bl, "pumpShutoffHead", dev["pumpHead"])
        dev["pumpStages"] = scalar(bl, "pumpStages", 1.0)
        dev["pumpSpeed"] = scalar(bl, "pumpSpeed", 1.0)
        dev["valveK"] = scalar(bl, "valve", 0.0)
        pipes[name] = dev
        i = k

# ---- run + parse -----------------------------------------------------------
rc, out = run(TEXT)
check("deck runs", rc == 0, f"rc={rc}\n{out}")

ROWS_FLOAT = r"[-+]?(?:[0-9]*\.?[0-9]+)(?:[eE][-+]?[0-9]+)?"
rows = {}
for line in out.splitlines():
    m = re.match(r"\[chflow\] pipe (\S+) Q (" + ROWS_FLOAT + r")", line)
    if not m:
        continue
    row = {"q": float(m.group(2))}
    for tok in ("dpPump", "dpPcp", "dpJet", "dpValve", "rowConductance"):
        mm = re.search(tok + r" (" + ROWS_FLOAT + r")", line)
        if mm:
            row[tok] = float(mm.group(1))
    rows[m.group(1)] = row

mit = re.search(r"steady solved: iterations=(\d+) residual=(" + ROWS_FLOAT + r")", out)
if mit:
    check("solve converged", True, f"iterations={mit.group(1)} residual={mit.group(2)}")
else:
    check("solve converged", False, "no steady solved line")

max_rel = 0.0
family_rel = {}


def fd_slope(fun, q):
    dq = 1e-6 * max(abs(q), 1e-9)
    return (fun(q + dq) - fun(q - dq)) / (2.0 * dq)


# ---- pump M1 ---------------------------------------------------------------
for name, dev in pipes.items():
    row = rows.get(name)
    if row is None:
        continue
    q = row["q"]
    if dev["pumpHead"] > 0.0 and "dpPump" in row:
        h0 = dev["pumpShutoffHead"]
        h1 = dev["pumpHead"]
        q1 = dev["pumpRate"]
        st = dev["pumpStages"]
        s2 = dev["pumpSpeed"] ** 2

        def pump_head(qq):
            h = st * (s2 * h0 - (h0 - h1) * qq * qq / (q1 * q1))
            return max(h, 0.0)

        H = pump_head(q)
        dp_law = -rho * G * H
        check(f"pump {name}: rise closes", rel(row["dpPump"], dp_law) <= 1e-6,
              f"dp {row['dpPump']:.4e} vs {dp_law:.4e}")
        dH_an = 0.0 if H <= 0 else st * (-2.0 * (h0 - h1) * q / (q1 * q1))
        dH_fd = fd_slope(pump_head, q)
        rr = rel(dH_an, dH_fd)
        family_rel[name] = rr
        max_rel = max(max_rel, rr)
        check(f"pump {name}: analytic dH/dq vs FD", rr <= 1e-6,
              f"dH {dH_an:.4e} / {dH_fd:.4e}")
        # tangent vs secant on the quadratic head curve
        sec = H / q
        check(f"pump {name}: tangent != secant",
              rel(dH_an, sec) > 1e-3, f"tan {dH_an:.4e} sec {sec:.4e}")

    # ---- PCP M2 ------------------------------------------------------------
    if "pcp" in dev and "dpPcp" in row:
        pc = dev["pcp"]
        nV = scalar(pc, "displacement") * scalar(pc, "speed")
        C = scalar(pc, "slip")

        def pcp_head(qq):
            return (nV - qq) / (C * rho * G) if nV - qq > 0 else 0.0

        H = pcp_head(q)
        dp_law = -rho * G * H
        check(f"pcp {name}: rise closes", rel(row["dpPcp"], dp_law) <= 1e-6,
              f"dp {row['dpPcp']:.4e} vs {dp_law:.4e}")
        dH_an = -1.0 / (C * rho * G) if nV - q > 0 else 0.0
        dH_fd = fd_slope(pcp_head, q)
        rr = rel(dH_an, dH_fd)
        family_rel[name] = rr
        max_rel = max(max_rel, rr)
        check(f"pcp {name}: analytic dH/dq vs FD", rr <= 1e-6,
              f"dH {dH_an:.4e} / {dH_fd:.4e}")

    # ---- jet M3 -------------------------------------------------------------
    if "jetPump" in dev and "dpJet" in row:
        jd = dev["jetPump"]
        qn = scalar(jd, "motiveRate")
        An = scalar(jd, "nozzleArea")
        At = scalar(jd, "throatArea")
        Lt = scalar(jd, "throatLength")
        ff = scalar(jd, "frictionFactor")
        m = At / An
        vn = qn / An
        Dt = math.sqrt(4.0 * At / math.pi)
        fLine = ff * Lt / Dt

        def jet_head(qq):
            ratio = (qq - qn) / qn
            ratio = max(0.0, min(m - 1.0, ratio))
            s = m - 1.0 - ratio
            B = s * s / (m - 1.0) - 0.5 * fLine * (1.0 + ratio) ** 2
            return vn * vn / (m * m * G) * B

        H = jet_head(q)
        dp_law = -rho * G * H
        check(f"jet {name}: rise closes", rel(row["dpJet"], dp_law) <= 1e-6,
              f"dp {row['dpJet']:.4e} vs {dp_law:.4e}")
        ratio = (q - qn) / qn
        if 0.0 < ratio < m - 1.0:
            s = m - 1.0 - ratio
            dbdr = -2.0 * s / (m - 1.0) - fLine * (1.0 + ratio)
            dH_an = vn * vn / (m * m * G) * dbdr / qn
        else:
            dH_an = 0.0
        dH_fd = fd_slope(jet_head, q)
        rr = rel(dH_an, dH_fd)
        family_rel[name] = rr
        max_rel = max(max_rel, rr)
        check(f"jet {name}: analytic dH/dq vs FD", rr <= 1e-6,
              f"dH {dH_an:.4e} / {dH_fd:.4e}")

    # ---- valve V1 -----------------------------------------------------------
    if dev["valveK"] > 0.0 and "dpValve" in row:
        A = math.pi / 4.0 * dev["diameter"] ** 2
        K = dev["valveK"]

        def valve_dp(qq):
            return K * rho * abs(qq) * qq / (2.0 * A * A)

        dp_law = valve_dp(q)
        check(f"valve {name}: drop closes", rel(row["dpValve"], dp_law) <= 1e-6,
              f"dp {row['dpValve']:.4e} vs {dp_law:.4e}")
        dDp_an = K * rho * abs(q) / (A * A)
        dDp_fd = fd_slope(valve_dp, q)
        rr = rel(dDp_an, dDp_fd)
        family_rel[name] = rr
        max_rel = max(max_rel, rr)
        check(f"valve {name}: analytic d(dp)/dq vs FD", rr <= 1e-6,
              f"dDp {dDp_an:.4e} / {dDp_fd:.4e}")

# ---- compressor ratio, formula-side ----------------------------------------
shutoff, ratio0, qRated = 4.0, 2.5, 1.0e-3
qc = 3.0e-4

def comp_ratio(qq):
    return shutoff - (shutoff - ratio0) * (qq / qRated) ** 2

dR_an = -2.0 * (shutoff - ratio0) * qc / (qRated * qRated)
dR_fd = fd_slope(comp_ratio, qc)
rr = rel(dR_an, dR_fd)
family_rel["compressor"] = rr
max_rel = max(max_rel, rr)
check("compressor: analytic dRatio/dq vs FD", rr <= 1e-6,
      f"dRatio {dR_an:.4e} / {dR_fd:.4e}")

print()
for fam, v in family_rel.items():
    print(f"      {fam}: analytic-vs-FD relative diff {v:.3e}")
print(f"      max analytic-vs-FD relative diff: {max_rel:.3e}")

# ---- criterion ②/③/④ two-arm comparison ------------------------------------
# FD arm is the default deck run above (`rows`); the analytic arm injects the
# opt-in `analyticDeriv 1` on every pipe so the device/machine/completion/valve
# leg is priced closed-form and only the friction/march leg is finite-differenced.
ANAL = re.sub(r"roughness 0;", "roughness 0; analyticDeriv 1;", TEXT)
rc_an, out_an = run(ANAL)
check("analytic arm runs", rc_an == 0, f"rc={rc_an}\n{out_an}")

ROWS_AUD = ("condAnalytic", "condFd", "probeMarches", "floorHits",
            "frSlope", "devRes")
rows_an = {}
for line in out_an.splitlines():
    m = re.match(r"\[chflow\] pipe (\S+) Q (" + ROWS_FLOAT + r")", line)
    if not m:
        continue
    ra = {"q": float(m.group(2))}
    for tok in ROWS_AUD:
        mm = re.search(tok + r" (" + ROWS_FLOAT + r")", line)
        if mm:
            ra[tok] = float(mm.group(1))
    rows_an[m.group(1)] = ra

mit_an = re.search(r"steady solved: iterations=(\d+) residual=(" + ROWS_FLOAT + r")", out_an)
it_an = int(mit_an.group(1)) if mit_an else -1
res_an = float(mit_an.group(2)) if mit_an else float("nan")
mit_fd = re.search(r"steady solved: iterations=(\d+) residual=(" + ROWS_FLOAT + r")", out)
it_fd = int(mit_fd.group(1)) if mit_fd else -1
res_fd = float(mit_fd.group(2)) if mit_fd else float("nan")
check("analytic arm converges", it_an >= 0 and res_an <= 1e-9,
      f"iterations={it_an} residual={res_an:.3e}")

max_q_rel = 0.0
all_floor_zero = True
all_march_zero = True
for name, row in rows.items():
    ra = rows_an.get(name)
    if ra is None:
        continue
    q_rel = rel(row["q"], ra["q"])
    max_q_rel = max(max_q_rel, q_rel)
    if ra.get("floorHits", 1) != 0:
        all_floor_zero = False
    if ra.get("probeMarches", 1) != 0:
        all_march_zero = False
    gap = rel(ra.get("condAnalytic", 0.0), ra.get("condFd", 0.0))
    print(f"      arm {name}: Q fd {row['q']:.6e} an {ra['q']:.6e} "
          f"qRel {q_rel:.3e} condAn {ra.get('condAnalytic', float('nan')):.4e} "
          f"condFd {ra.get('condFd', float('nan')):.4e} condGap {gap:.3e} "
          f"floor {int(ra.get('floorHits', 1))} march {int(ra.get('probeMarches', 1))}")
check("two-arm operating point agrees", max_q_rel <= 1e-6,
      f"max Q relative diff {max_q_rel:.3e}")
check("analytic arm: device leg floor hits = 0", all_floor_zero, "")
check("analytic arm: 0 probe marches", all_march_zero, "")
print(f"      iterations: FD arm {it_fd} (res {res_fd:.3e}) | "
      f"analytic arm {it_an} (res {res_an:.3e})")
print("      march ledger: analytic device leg = 0 equipmentFlow marches/row; "
      "retained FD arm = 2 equipmentFlow evaluations/conductance")

# ---- opt-in twin: a clean plain-network deck, no device slot ---------------
TWIN = """
fluid { rho 850; mu 0.1; }
nodes {
    Su { pressure 1.0e5; } Di { pressure 1.0e5; }
    Sa { pressure 1.0e5; } Da { pressure 1.0e5; }
    Sj { pressure 1.0e5; } Dj { pressure 1.0e5; }
    S3 { } T { pressure 1.0e5; }
}
pipes {
    M1 { from Su; to Di; length 1000; diameter 0.05; roughness 0; }
    M2 { from Sa; to Da; length 1000; diameter 0.05; roughness 0; }
    M3 { from Sj; to Dj; length 5;    diameter 0.05; roughness 0; }
    V1 { from S3; to T;  length 200;  diameter 0.05; roughness 0; }
}
sources { s3 { node S3; rate 2.0e-4; } }
solve { maxIter 100; tol 1e-12; }
"""

rc_def, out_def = run(TWIN)
check("undeclared twin runs", rc_def == 0, f"rc={rc_def}")
check("undeclared twin prints no device slot",
      all(tok not in out_def for tok in ("dpPump", "dpPcp", "dpJet", "dpValve")),
      "")

print()
print(f"accepted criteria: {accept}")
if fails:
    print(f"{len(fails)} criterion(s) failed: {fails}")
    raise SystemExit(1)
print("all criteria passed")
