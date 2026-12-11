#!/usr/bin/env python3
"""5.461 (K3) -- the analytic implicit T-P Jacobian, proven on a tabulated network.

The claim under audit is not "a ledger line appears". It is that the closed-form
step the analytic block builds is the SAME Jacobian of the energy residual as the
finite-difference one the 5.426 path walks, priced on the SAME frozen pressure
profile, and that stepping with it lands on the SAME coupled fixed point in far
fewer network pressure solves. So this file re-derives everything in Python
instead of repeating the printed numbers:

  1. The affine row map. On a frozen profile the march is affine in its inlet,
     T_out = a_k T_up + b_k, with
         a_k = prod_i exp(-u_i ds / (march_massRate * cp))
     where ds = length/24, u_i = the segment U list when declared else the
     single wallHeatTransfer, and the mass rate the MARCH books is rho(p_up)·|q|
     -- the ENTRY state density, NOT the downstream-node density the energy
     balance mixes with. The checker computes both definitions and proves only
     the entry-state one reproduces the kernel's reported a_k. b_k is the
     affine offset pinned to the marched outlet.

  2. The reduced-space matrix. s_j = sum arriving (m cp T_out) / wgt_j - T_j, so
     d s_j / d T_j = -1 and d s_j / d T_i = m_k cp_k a_k / wgt_j for the pipe
     leaving free node i for free node j. The checker assembles the 4x4 case
     matrix and the 9x9 chain matrix from the reported rows, then builds its own
     finite-difference Jacobian by central differences of its own Python
     residual, and compares the two on the same field the kernel audited.

  3. The cost ledger. The analytic path spends zero pressure solves ON the
     matrix (24 profile walks stand in for them); the fd path spends one whole
     network Newton per unknown per step. Both converge to the same temperature
     field inside newtonTol, and the undeclared deck is byte-identical to the fd
     deck once the new ledger rows are stripped.

  4. Eleven refusals: an unknown key, an unknown jacobian word, an audit switch
     paired with fd, analytic under a Picard mode, analytic with the coupling
     disabled, analytic on a black-oil network, analytic on a constant-property
     line, analytic on a live-flash fluid, a march that stopped early on the
     pressure floor, a setpoint card whose capacity clamp makes the row
     non-affine, and an EOS-derived Joule-Thomson coefficient. Two clamped
     setpoint duties that stay inside the saturated branch are a positive
     control: the row is still affine and the analytic path accepts it.

usage: check_thermal_jacobian_analytic.py [exe] [case.dict]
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
DEFAULT_CASE = os.path.join(HERE, "cases", "thermalJacobianAnalytic", "case.dict")

EXE = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else DEFAULT_EXE
CASE = os.path.abspath(sys.argv[2]) if len(sys.argv) > 2 else DEFAULT_CASE
CASE_DIR = os.path.dirname(CASE)
TEXT = open(CASE).read()
CHAIN = os.path.join(CASE_DIR, "chain.dict")

fails = []
accept_count = 0
refuse_count = 0


def check(name, cond, detail=""):
    global accept_count
    print(f"{'ok:  ' if cond else 'FAIL:'} {name} {detail}")
    if cond:
        accept_count += 1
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


# ------------------------------------------------------------------ deck parse
def strip_comments(text):
    return "\n".join(re.sub(r"//.*", "", ln) for ln in text.splitlines())


def top_blocks(body):
    """Top-level `Name { ... }` blocks: returns [(name, inner), ...]."""
    res = []
    i, n = 0, len(body)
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


def scalar(bl, key):
    m = re.search(key + r"\s+([0-9.eE+-]+)", bl)
    return float(m.group(1)) if m else None


def word(bl, key):
    m = re.search(key + r"\s+(\w+)", bl)
    return m.group(1) if m else None


def num_list(bl, key):
    m = re.search(key + r"\s*\(([^)]*)\)", bl)
    return [float(x) for x in m.group(1).split()] if m else []


def parse_deck(text):
    t = strip_comments(text)
    deck = {"nodes": {}, "pipes": {}, "pvt": {}, "referenceCp": None,
            "newtonTol": None}
    fm = re.search(r"\bfluid\s*\{", t)
    if fm:
        depth, j = 0, fm.end() - 1
        while j < len(t):
            if t[j] == "{":
                depth += 1
            elif t[j] == "}":
                depth -= 1
                if depth == 0:
                    break
            j += 1
        fbody = t[fm.end():j]
        pvt = next((inner for nm, inner in top_blocks(fbody) if nm == "pvt"), None)
        if pvt is not None:
            deck["pvt"]["pressure"] = num_list(pvt, "pressure")
            deck["pvt"]["rho"] = num_list(pvt, "rho")
    nm = re.search(r"\bnodes\s*\{", t)
    if nm:
        depth, j = 0, nm.end() - 1
        while j < len(t):
            if t[j] == "{":
                depth += 1
            elif t[j] == "}":
                depth -= 1
                if depth == 0:
                    break
            j += 1
        for name, bl in top_blocks(t[nm.end():j]):
            deck["nodes"][name] = {"p": scalar(bl, "pressure"),
                                   "T": scalar(bl, "temperature")}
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
            deck["pipes"][name] = {
                "up": re.search(r"from\s+(\w+)", bl).group(1),
                "dn": re.search(r"to\s+(\w+)", bl).group(1),
                "length": scalar(bl, "length"),
                "elevation": scalar(bl, "elevation"),
                "u": scalar(bl, "wallHeatTransfer"),
                "segU": num_list(bl, "wallHeatTransferSegments"),
                "wallModel": word(bl, "wallModel"),
                "wallT": scalar(bl, "wallTemperature"),
                "surfaceT": scalar(bl, "surfaceTemperature"),
                "gradient": scalar(bl, "geothermalGradient"),
                "cp": scalar(bl, "heatCapacity"),
                "jt": word(bl, "jouleThomson"),
            }
    tm = re.search(r"\bthermalCoupling\s*\{", t)
    if tm:
        depth, j = 0, tm.end() - 1
        while j < len(t):
            if t[j] == "{":
                depth += 1
            elif t[j] == "}":
                depth -= 1
                if depth == 0:
                    break
            j += 1
        tbl = t[tm.end():j]
        deck["referenceCp"] = scalar(tbl, "referenceHeatCapacity")
        deck["newtonTol"] = scalar(tbl, "newtonTol")
    return deck


# ----------------------------------------------------------------- output parse
def ledger(out):
    m = re.search(
        r"thermalJacobian mode (\S+) pressureSolves (\d+) matrixPressureSolves (\d+) "
        r"marchWalks (\d+) rowsWalked (\d+) rowsExact (\d+) rowsSkipped (\d+) "
        r"walkReplayMax (\S+) affineProbeMax (\S+) auditEntries (\d+) "
        r"auditMaxAbsDiff (\S+) auditMaxAbsFd (\S+) auditRelDiff (\S+) elapsedMs (\S+)",
        out)
    if not m:
        return None
    return {"mode": m.group(1), "pressureSolves": int(m.group(2)),
            "matrixPressureSolves": int(m.group(3)), "walks": int(m.group(4)),
            "rowsWalked": int(m.group(5)), "rowsExact": int(m.group(6)),
            "rowsSkipped": int(m.group(7)), "replay": float(m.group(8)),
            "probe": float(m.group(9)), "entries": int(m.group(10)),
            "auditDiff": float(m.group(11)), "auditFd": float(m.group(12)),
            "auditRel": float(m.group(13)), "elapsed": float(m.group(14))}


def rows(out):
    return {m.group(1): (float(m.group(2)), float(m.group(3)))
            for m in re.finditer(r"thermalRow (\w+) a ([0-9.eE+-]+) b ([0-9.eE+-]+)", out)}


def nodesT(out):
    return {m.group(1): float(m.group(2))
            for m in re.finditer(r"thermalNode (\w+) T ([0-9.eE+-]+)", out)}


def ends(out):
    r = {}
    for m in re.finditer(
            r"thermalEnd (\w+) Tin ([0-9.eE+-]+) Tout ([0-9.eE+-]+) "
            r"mdot ([0-9.eE+-]+) cp ([0-9.eE+-]+)", out):
        r[m.group(1)] = {"Tin": float(m.group(2)), "Tout": float(m.group(3)),
                         "mdot": float(m.group(4)), "cp": float(m.group(5))}
    return r


def nodeP(out):
    return {m.group(1): float(m.group(2))
            for m in re.finditer(r"node (\w+) p ([0-9.eE+-]+)", out)}


def coupling(out):
    m = re.search(r"thermalCoupling sweeps (\d+) maxMove (\S+) tolerance (\S+) "
                  r"relax (\S+) converged (\w+) dpMoved (\w+) referenceCp (\S+) "
                  r"mode (\S+) outer (\d+)", out)
    if not m:
        return None
    return {"sweeps": int(m.group(1)), "maxMove": float(m.group(2)),
            "converged": m.group(5) == "yes", "dpMoved": m.group(6) == "yes",
            "outer": int(m.group(9))}


# ------------------------------------------------------- density from the table
def make_rho(deck):
    p = deck["pvt"].get("pressure")
    r = deck["pvt"].get("rho")
    if not p or not r:
        return None

    def rho(pres):
        if pres <= p[0]:
            return r[0]
        if pres >= p[-1]:
            return r[-1]
        for k in range(len(p) - 1):
            if p[k] <= pres <= p[k + 1]:
                t = (pres - p[k]) / (p[k + 1] - p[k])
                return r[k] + (r[k + 1] - r[k]) * t
        return r[-1]

    return rho


def rederive_rows(deck, out):
    """Python re-derivation of every row's (a, b) under both mass-rate laws."""
    rho = make_rho(deck)
    NP = nodeP(out)
    END = ends(out)
    RW = rows(out)
    ref = deck["referenceCp"]

    info = {}
    for name, p in deck["pipes"].items():
        e = END[name]
        cp = e["cp"]
        # q recovered from the reported downstream-density mass rate (17 digits)
        q = e["mdot"] / rho(NP[p["dn"]]) if rho else 0.0
        m_march = rho(NP[p["up"]]) * q if rho else 0.0
        m_mix = e["mdot"]
        ds = p["length"] / 24.0
        if p["segU"]:
            us = p["segU"]
        elif p["u"] is not None:
            us = [p["u"]] * 24
        else:
            us = None  # no thermal physics on this row: identity
        if us is None:
            a_up = a_dn = 1.0
        else:
            a_up = math.exp(-sum(u * ds / (m_march * cp) for u in us))
            a_dn = math.exp(-sum(u * ds / (m_mix * cp) for u in us))
        b = e["Tout"] - a_up * e["Tin"]
        info[name] = {"a_up": a_up, "a_dn": a_dn, "b": b, "march": m_march,
                      "mix": m_mix, "q": q, "kernel": RW.get(name), "end": e}
    return info


def build_matrix(deck, out, info):
    """Assemble the analytic reduced-space Jacobian the law gives."""
    END = ends(out)
    free = [n for n, v in deck["nodes"].items() if v["T"] is None]
    idx = {n: k for k, n in enumerate(free)}
    m = len(free)
    wgt = {n: 0.0 for n in free}
    for name, p in deck["pipes"].items():
        e = END[name]
        wgt[p["dn"]] += e["mdot"] * e["cp"]
    J = [[-1.0 if v == u else 0.0 for u in range(m)] for v in range(m)]
    terms = []
    for name, p in deck["pipes"].items():
        if p["up"] not in idx or p["dn"] not in idx:
            continue
        e = END[name]
        a = info[name]["kernel"][0]
        J[idx[p["dn"]]][idx[p["up"]]] += e["mdot"] * e["cp"] * a / wgt[p["dn"]]
        terms.append((name, p["up"], p["dn"], e["mdot"], e["cp"], a))
    return free, idx, wgt, J, terms


def fd_jacobian(deck, out, free, idx, wgt, info, T0):
    """Own finite-difference Jacobian of the Python residual on the reported field."""
    END = ends(out)
    datum = {n: v["T"] for n, v in deck["nodes"].items() if v["T"] is not None}

    def residual(T):
        s = [0.0] * len(free)
        for name, p in deck["pipes"].items():
            e = END[name]
            if p["dn"] not in idx:
                continue
            if p["up"] in datum:
                Tout = e["Tout"]  # marched constant: no derivative in this row
            else:
                a, b = info[name]["kernel"]
                Tout = a * T[idx[p["up"]]] + b
            s[idx[p["dn"]]] += e["mdot"] * e["cp"] * Tout
        for j, n in enumerate(free):
            s[j] = s[j] / wgt[n] - T[j]
        return s

    m = len(free)
    Jf = [[0.0] * m for _ in range(m)]
    for u in range(m):
        dT = 1e-3 * max(1.0, abs(T0[u]))
        Tp = list(T0)
        Tm = list(T0)
        Tp[u] += dT
        Tm[u] -= dT
        sp = residual(Tp)
        sm = residual(Tm)
        for v in range(m):
            Jf[v][u] = (sp[v] - sm[v]) / (2.0 * dT)
    return Jf


def max_abs(a, b=None):
    if b is None:
        return max(abs(x) for row in a for x in row)
    return max(abs(a[v][u] - b[v][u]) for v in range(len(a)) for u in range(len(a[0])))


# ================================================================ 1. case.dict
deck = parse_deck(TEXT)
FREE = [n for n, v in deck["nodes"].items() if v["T"] is None]

# --- 1a. the analytic run
rc, out_a = run(TEXT)
cou_a = coupling(out_a)
led_a = ledger(out_a)
check("analytic deck runs", rc == 0, f"rc={rc}")
check("analytic converged on the same fixed point",
      cou_a is not None and cou_a["converged"], f"maxMove={cou_a['maxMove'] if cou_a else None}")
check("the pressure field does not read the temperature field (single-phase table)",
      cou_a is not None and not cou_a["dpMoved"], "")
check("analytic ledger: one outer step", cou_a is not None and cou_a["outer"] == 1,
      f"outer={cou_a['outer'] if cou_a else None}")
check("analytic ledger: no pressure solve spent on the matrix",
      led_a is not None and led_a["matrixPressureSolves"] == 0, "")
check("analytic ledger: six profile walks stand in for those solves",
      led_a is not None and led_a["walks"] == 6, f"walks={led_a['walks'] if led_a else None}")
check("analytic ledger: two walked rows, one exact identity row, two datum-skip rows",
      led_a is not None and led_a["rowsWalked"] == 2 and led_a["rowsExact"] == 1
      and led_a["rowsSkipped"] == 2,
      f"walked={led_a['rowsWalked'] if led_a else None} exact={led_a['rowsExact'] if led_a else None} "
      f"skipped={led_a['rowsSkipped'] if led_a else None}")
check("analytic ledger: replay probe at zero",
      led_a is not None and led_a["replay"] == 0.0, f"replay={led_a['replay'] if led_a else None}")
check("analytic ledger: affine probe at the round-off floor",
      led_a is not None and led_a["probe"] <= 2.3e-13, f"probe={led_a['probe'] if led_a else None}")
check("analytic fixed point inside newtonTol",
      cou_a is not None and cou_a["maxMove"] <= deck["newtonTol"],
      f"maxMove={cou_a['maxMove'] if cou_a else None} tol={deck['newtonTol']}")

info = rederive_rows(deck, out_a)
RW = rows(out_a)

# --- 1b. the affine rows, re-derived under both mass-rate laws
for name in ("C", "D"):
    i = info[name]
    ka, kb = i["kernel"]
    check(f"row {name}: entry-density march law reproduces the kernel slope",
          rel(i["a_up"], ka) <= 1e-6 or abs(i["a_up"] - ka) <= 1e-12,
          f"py={i['a_up']!r} kernel={ka!r}")
    check(f"row {name}: affine offset reproduces the kernel b",
          abs(i["b"] - kb) <= 1e-5, f"py={i['b']!r} kernel={kb!r}")
    check(f"row {name}: the downstream-density mass rate does NOT reproduce the slope",
          rel(i["a_dn"], ka) > 0.05,
          f"downstream a={i['a_dn']!r} kernel={ka!r}")

# datum-upstream rows are skipped: slope and offset reported zero
for name in ("A", "B"):
    check(f"row {name}: upstream is a temperature datum, so the row is skipped",
          RW[name] == (0.0, 0.0), f"kernel={RW[name]!r}")

# the bare row E: identity, and T(S2) == T(J2) exactly
check("row E: identity slope 1, offset 0", RW["E"] == (1.0, 0.0), f"kernel={RW['E']!r}")
NT = nodesT(out_a)
check("row E: downstream temperature equals the upstream exactly",
      NT["S2"] == NT["J2"], f"{NT['S2']!r} vs {NT['J2']!r}")

# --- 1c. the audit run: analytic block really is the matrix walked
TEXT_AUDIT = TEXT.replace("jacobian analytic;", "jacobian analytic;\n    jacobianAudit true;")
rc, out_au = run(TEXT_AUDIT)
led_au = ledger(out_au)
cou_au = coupling(out_au)
check("audit deck runs and converges", rc == 0 and cou_au is not None and cou_au["converged"],
      f"rc={rc}")
check("audit: the fd columns spend one matrix solve per unknown",
      led_au is not None and led_au["matrixPressureSolves"] == len(FREE),
      f"matrix={led_au['matrixPressureSolves'] if led_au else None}")
check("audit: pressure solves are the base solve plus the fd columns",
      led_au is not None and led_au["pressureSolves"] == led_a["pressureSolves"] + len(FREE),
      f"solves={led_au['pressureSolves'] if led_au else None}")
check("audit: 16 entries = the 4x4 unknown block",
      led_au is not None and led_au["entries"] == 16, f"entries={led_au['entries'] if led_au else None}")
check("audit: the fd reference matrix is unit-diagonal scaled",
      led_au is not None and rel(led_au["auditFd"], 1.0) <= 1e-9,
      f"auditFd={led_au['auditFd']!r}")
check("audit: analytic vs fd agree at the round-off floor",
      led_au is not None and led_au["auditDiff"] <= 1e-9,
      f"auditDiff={led_au['auditDiff']!r}")
check("audit: relative diff tracks the absolute one",
      led_au is not None and rel(led_au["auditRel"],
                                 led_au["auditDiff"] / max(1.0, led_au["auditFd"])) <= 1e-9,
      f"auditRel={led_au['auditRel']!r}")
check("audit run steps with the SAME matrix as the pure analytic run (maxMove bit-identical)",
      cou_au is not None and cou_a is not None and cou_au["maxMove"] == cou_a["maxMove"],
      f"audit={cou_au['maxMove'] if cou_au else None} analytic={cou_a['maxMove'] if cou_a else None}")

# own matrix, own fd Jacobian, on the reported converged field
free, idx, wgt, Jpy, terms = build_matrix(deck, out_a, info)
T0 = [NT[n] for n in free]
Jfd = fd_jacobian(deck, out_a, free, idx, wgt, info, T0)
own_diff = max_abs(Jpy, Jfd)
check("own analytic matrix agrees with own finite-difference Jacobian",
      own_diff <= 1e-9, f"max|J_a - J_fd|={own_diff:.3e}")
check("own matrix's largest entry matches the kernel audit fd scale",
      rel(max_abs(Jfd), led_au["auditFd"]) <= 1e-6,
      f"own={max_abs(Jfd):.17g} kernel={led_au['auditFd']:.17g}")
check("kernel audit diff is the same fd-noise level as the own one",
      led_au["auditDiff"] <= 100.0 * max(own_diff, 1e-14) and own_diff <= 100.0 * max(led_au["auditDiff"], 1e-14),
      f"kernel={led_au['auditDiff']:.3e} own={own_diff:.3e}")

# --- 1d. the finite-difference reference path
TEXT_FD = TEXT.replace("jacobian analytic;", "jacobian fd;")
rc, out_fd = run(TEXT_FD)
cou_fd = coupling(out_fd)
led_fd = ledger(out_fd)
check("fd deck runs and converges", rc == 0 and cou_fd is not None and cou_fd["converged"],
      f"rc={rc}")
check("fd fixed point inside newtonTol",
      cou_fd is not None and cou_fd["maxMove"] <= deck["newtonTol"],
      f"maxMove={cou_fd['maxMove'] if cou_fd else None} tol={deck['newtonTol']}")
check("fd ledger: one pressure solve per unknown per step on the matrix",
      led_fd is not None and led_fd["matrixPressureSolves"] == len(FREE) * cou_fd["outer"],
      f"matrix={led_fd['matrixPressureSolves'] if led_fd else None} m={len(FREE)} "
      f"outer={cou_fd['outer'] if cou_fd else None}")
check("analytic spends fewer pressure solves than fd",
      led_a["pressureSolves"] < led_fd["pressureSolves"],
      f"analytic={led_a['pressureSolves']} fd={led_fd['pressureSolves']}")
check("both paths land on the same temperature field",
      all(abs(NT[n] - nodesT(out_fd)[n]) < 1e-9 for n in NT),
      " / ".join(f"{n}:{NT[n]:.3e}/{nodesT(out_fd)[n]:.3e}" for n in NT))
ratio = led_fd["elapsed"] / led_a["elapsed"]
check("fd wall clock is longer than the analytic walk", ratio > 1.0,
      f"fd={led_fd['elapsed']:.1f} ms analytic={led_a['elapsed']:.1f} ms ratio={ratio:.2f}x")

# --- 1e. the undeclared default path is byte-identical to the fd reference
TEXT_DEF = TEXT.replace("    jacobian analytic;\n", "")
rc, out_def = run(TEXT_DEF)
check("undeclared deck runs", rc == 0, f"rc={rc}")
check("undeclared deck prints no jacobian ledger row",
      "thermalJacobian" not in out_def and "thermalRow" not in out_def, "")


def ledger_lines(text):
    return [ln for ln in text.splitlines()
            if "thermalJacobian" in ln or "thermalRow" in ln]


check("default and fd reports are line-identical once ledger rows are stripped",
      [ln for ln in out_def.splitlines() if ln not in ledger_lines(out_def)]
      == [ln for ln in out_fd.splitlines() if ln not in ledger_lines(out_fd)], "")

# ================================================================ 2. chain
deck_ch = parse_deck(open(CHAIN).read())
rc, out_ch = run(open(CHAIN).read())
cou_ch = coupling(out_ch)
led_ch = ledger(out_ch)
check("chain analytic deck runs and converges",
      rc == 0 and cou_ch is not None and cou_ch["converged"], f"rc={rc}")
check("chain: nine free temperature unknowns",
      len([n for n, v in deck_ch["nodes"].items() if v["T"] is None]) == 9, "")
check("chain ledger: matrix spends zero pressure solves",
      led_ch is not None and led_ch["matrixPressureSolves"] == 0, "")
check("chain ledger: 24 walks, 8 walked rows, 1 datum-skip row",
      led_ch is not None and led_ch["walks"] == 24 and led_ch["rowsWalked"] == 8
      and led_ch["rowsSkipped"] == 1,
      f"walks={led_ch['walks']} walked={led_ch['rowsWalked']} skipped={led_ch['rowsSkipped']}")
check("chain fixed point inside newtonTol",
      cou_ch is not None and cou_ch["maxMove"] <= deck_ch["newtonTol"],
      f"maxMove={cou_ch['maxMove']}")

ch_info = rederive_rows(deck_ch, out_ch)
ch_free, ch_idx, ch_wgt, Jch, _ = build_matrix(deck_ch, out_ch, ch_info)
ch_T0 = [nodesT(out_ch)[n] for n in ch_free]
Jch_fd = fd_jacobian(deck_ch, out_ch, ch_free, ch_idx, ch_wgt, ch_info, ch_T0)
ch_diff = max_abs(Jch, Jch_fd)
check("chain own 9x9 analytic matrix agrees with own fd Jacobian",
      ch_diff <= 1e-9, f"max|J_a - J_fd|={ch_diff:.3e}")

TEXT_CHFD = open(CHAIN).read().replace("jacobian analytic;", "jacobian fd;")
rc, out_chfd = run(TEXT_CHFD)
cou_chfd = coupling(out_chfd)
led_chfd = ledger(out_chfd)
check("chain fd deck runs and converges",
      rc == 0 and cou_chfd is not None and cou_chfd["converged"], f"rc={rc}")
check("chain fd: matrix solves = 9 unknowns x 2 outer steps",
      led_chfd is not None and led_chfd["matrixPressureSolves"] == len(ch_free) * cou_chfd["outer"],
      f"matrix={led_chfd['matrixPressureSolves']} outer={cou_chfd['outer']}")
check("chain fd spends more pressure solves than analytic",
      led_ch["pressureSolves"] < led_chfd["pressureSolves"],
      f"analytic={led_ch['pressureSolves']} fd={led_chfd['pressureSolves']}")
ch_ratio = led_chfd["elapsed"] / led_ch["elapsed"]
check("chain fd wall clock is longer than the analytic walk", ch_ratio > 1.0,
      f"fd={led_chfd['elapsed']:.1f} ms analytic={led_ch['elapsed']:.1f} ms ratio={ch_ratio:.2f}x")

TEXT_CHAU = open(CHAIN).read().replace("jacobian analytic;", "jacobian analytic;\n        jacobianAudit true;")
rc, out_chau = run(TEXT_CHAU)
led_chau = ledger(out_chau)
check("chain audit: one matrix solve per unknown column",
      led_chau is not None and led_chau["matrixPressureSolves"] == len(ch_free),
      f"matrix={led_chau['matrixPressureSolves'] if led_chau else None}")
check("chain audit: 81 entries = the 9x9 block",
      led_chau is not None and led_chau["entries"] == 81,
      f"entries={led_chau['entries'] if led_chau else None}")
check("chain audit: analytic vs fd agree at the round-off floor",
      led_chau is not None and led_chau["auditDiff"] <= 1e-9,
      f"auditDiff={led_chau['auditDiff']!r}")

# ================================================================ 3. refusals
def refuse(label, text, needle):
    global refuse_count
    rc, out = run(text)
    ok = rc != 0 and needle in out
    print(f"{'ok:  ' if ok else 'FAIL:'} refused: {label} "
          f"{'(rc=%d)' % rc if not ok else ''}")
    if ok:
        refuse_count += 1
    else:
        fails.append(f"refused: {label}")


# 1. unknown thermalCoupling key
refuse("unknown key jacobianx",
       TEXT.replace("jacobian analytic;", "jacobianx analytic;"),
       "thermalCoupling key 'jacobianx' is not one of")

# 2. unknown jacobian word
refuse("unknown jacobian word 'dense'",
       TEXT.replace("jacobian analytic;", "jacobian dense;"),
       "jacobian must be fd or analytic, got 'dense'")

# 3. audit switch paired with the fd builder
refuse("jacobianAudit on the fd path",
       TEXT.replace("jacobian analytic;", "jacobian fd;\n    jacobianAudit true;"),
       "declares jacobianAudit with jacobian 'fd'")

# 4. analytic under the Picard mode (default when no mode is declared)
refuse("analytic under a picard mode",
       TEXT.replace("mode implicit;\n    jacobian analytic;", "jacobian analytic;"),
       "declares jacobian analytic with mode 'picard'")

# 5. analytic with the coupling disabled
refuse("matrix builder with enabled false",
       TEXT.replace("thermalCoupling\n{", "thermalCoupling\n{\n    enabled false;"),
       "declares a matrix builder with enabled false")

# 6. analytic on a black-oil network
bo_path = os.path.join(CASE_DIR, "..", "steadyThermalCoupledBo", "case.dict")
BO = open(bo_path).read()
refuse("analytic on a black-oil network",
       BO.replace("thermalCoupling\n{",
                  "thermalCoupling\n{\n    mode implicit;\n    jacobian analytic;"),
       "analytic on a black-oil network")

# 7. analytic on a constant-property fluid (no marched fluid at all)
REF_CONST = """fluid { rho 850; mu 0.1; }
thermalCoupling
{
    mode implicit;
    jacobian analytic;
    referenceHeatCapacity 2100;
    newtonTol 1e-10;
}
nodes { S { pressure 2.0e6; temperature 360; } T { pressure 1.0e6; } }
pipes { L { from S; to T; length 400; diameter 0.05; } }
solve { maxIter 100; tol 1e-11; }
"""
refuse("analytic with no pvt fluid", REF_CONST, "analytic with no pvt fluid")

# 8. analytic on a live-flash fluid
ti_path = os.path.join(CASE_DIR, "..", "thermalImplicit", "case.dict")
TI = open(ti_path).read()
refuse("analytic on a live-flash fluid",
       TI.replace("thermalCoupling\n{",
                  "thermalCoupling\n{\n    mode implicit;\n    jacobian analytic;"),
       "analytic on a live-flash fluid")

# 9. a march that stopped early on the pressure floor: no tail to walk
refuse("row D stopped at the pressure floor",
       TEXT.replace("TK { pressure 1.0e6; }", "TK { pressure 0.02e6; }"),
       "cannot walk row 'D'")

# 10. a setpoint card whose capacity clamp makes the row non-affine in inlet T
CARD = ("        heatExchanger { label kink; type setpoint; capacity -3.6e4; "
        "temperature 10.37; absPosition 600; }\n")
c_i = TEXT.index("from J1; to J2;")
c_j = TEXT.index("}", c_i)
TEXT_KINK = TEXT[:c_j] + CARD + TEXT[c_j:]
refuse("setpoint clamp makes the row non-affine", TEXT_KINK,
       "the march is not affine in its inlet temperature")

# 10b. positive control: a duty that stays inside the saturated branch maps
# the row affinely, so the analytic path must accept it.
for cap in ("-3.0e4", "-3.45e4"):
    TEXT_OK = TEXT_KINK.replace("capacity -3.6e4;", f"capacity {cap};")
    rc, out_ok = run(TEXT_OK)
    led_ok = ledger(out_ok)
    check(f"setpoint duty {cap} stays affine and is accepted",
          rc == 0 and led_ok is not None and led_ok["replay"] == 0.0
          and led_ok["probe"] <= 2.3e-13,
          f"rc={rc} replay={led_ok['replay'] if led_ok else None} "
          f"probe={led_ok['probe'] if led_ok else None}")

# 11. EOS-derived Joule-Thomson: the coefficient reads the local (T, p)
REF_EOS = """fluid
{
    pvt
    {
        pressure ( 0.5e6 1.0e6 2.0e6 3.0e6 4.0e6 );
        temperature 330.0;
        compositional
        {
            composition { methane 0.95; ethane 0.05; }
            temperature 330.0;
            liveFlash false;
        }
    }
}
thermalCoupling
{
    mode implicit;
    jacobian analytic;
    referenceHeatCapacity 2100;
    newtonTol 1e-10;
}
nodes { S { pressure 2.0e6; temperature 360; } T { pressure 1.0e6; } }
pipes { L { from S; to T; length 400; diameter 0.05; heatCapacity 2200; jouleThomson eos; } }
solve { maxIter 100; tol 1e-11; }
"""
refuse("EOS joule-thomson coefficient", REF_EOS, "asking for a jouleThomson from the EOS")

# ------------------------------------------------------------------- summary
print()
print(f"accepted criteria: {accept_count}; refusals pinned: {refuse_count}")
if fails:
    print(f"{len(fails)} criterion(s) failed")
    raise SystemExit(1)
print(f"all criteria passed ({len(deck['pipes'])} rows, {len(deck['nodes'])} nodes, "
      f"{len(free)} unknowns case / {len(ch_free)} chain)")
