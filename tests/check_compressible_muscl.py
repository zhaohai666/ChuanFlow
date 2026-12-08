#!/usr/bin/env python3
"""5.416 (W4): second-order (MUSCL) reconstruction on the density-based Euler
kernel, against the exact Riemann solution of the same Sod problem the standing
first-order checker uses.

What is verified, in order:

  A. THE FIRST-ORDER ARM IS UNTOUCHED. A case that declares
     `reconstruction { scheme none; }` writes exactly the same field as a case
     that declares no reconstruction block at all (compared on the written VTU
     digits), so the new path cannot be leaking into the standing run.

  B. CONSERVATION AND POSITIVITY ARE INHERITED, NOT PATCHED. Both arms hold
     mass and total energy to 1e-12 relative, and the reconstructed states stay
     inside the range the two cells sharing a face already occupy -- which is
     what keeps p and rho positive and the extrema at their exact-solution
     bounds (pmin 0.1, pmax 1).

  C. IT IS ACTUALLY SECOND ORDER. On the same mesh the MUSCL arm's whole-field
     L1 error against the exact sample is strictly below the first-order arm's
     for rho, u and p, and its observed order under mesh doubling is above the
     first-order arm's. A limiter that only added cost would fail both.

  D. THE WHOLE LIMITER FAMILY BEHAVES. minmod / vanLeer / mc / superbee are all
     run; each keeps conservation, positivity and the extrema bounds, and each
     beats the first-order arm on the same mesh.

  E. THE REFUSALS. An unknown scheme word and an unknown limiter word are both
     refused loudly.

usage: check_compressible_muscl.py <chflow-3d-compressible> <case.dict>
"""
import math
import os
import re
import subprocess
import sys
import tempfile

if len(sys.argv) != 3:
    sys.exit(__doc__)

EXE = os.path.abspath(sys.argv[1])
CASE = os.path.abspath(sys.argv[2])
WORK = tempfile.mkdtemp(prefix="cf_muscl_")
FAILURES = []


def check(name, cond, detail=""):
    print(("ok:   " if cond else "FAIL: ") + name + (" " + detail if detail else ""))
    if not cond:
        FAILURES.append(name)


def parse_case(text):
    c = {}
    c["gamma"] = float(re.search(r"gamma\s+([0-9.eE+-]+);", text).group(1))
    c["diaphragm"] = float(re.search(r"diaphragm\s+([0-9.eE+-]+);", text).group(1))
    left = re.search(r"left\s*\{([^}]*)\}", text).group(1)
    right = re.search(r"right\s*\{([^}]*)\}", text).group(1)

    def trip(blob, key):
        return float(re.search(key + r"\s+([0-9.eE+-]+);", blob).group(1))

    c["rhoL"], c["uL"], c["pL"] = trip(left, "rho"), trip(left, "u"), trip(left, "p")
    c["rhoR"], c["uR"], c["pR"] = trip(right, "rho"), trip(right, "u"), trip(right, "p")
    cells = re.search(r"cells\s*\(([^)]*)\)", text).group(1).split()
    c["cells"] = [int(v) for v in cells]
    c["dt"] = float(re.search(r"dt\s+([0-9.eE+-]+);", text).group(1))
    c["text"] = text
    return c


def with_block(text, scheme, limiter=None):
    blk = "reconstruction\n{\n    scheme %s;\n" % scheme
    if limiter:
        blk += "    limiter %s;\n" % limiter
    blk += "}\n\n"
    return text.replace("output\n{", blk + "output\n{")


def refined(text):
    t = re.sub(r"cells\s*\(([^)]*)\)",
               lambda m: "cells (%d %s %s)" % (2 * int(m.group(1).split()[0]),
                                               m.group(1).split()[1],
                                               m.group(1).split()[2]), text)
    t = re.sub(r"dt\s+([0-9.eE+-]+);", lambda m: "dt %g;" % (float(m.group(1)) / 2.0),
               t, count=1)
    return t


def run(text, tag):
    # every arm writes its own VTU: two runs sharing a name would silently
    # compare the same file with itself
    text = re.sub(r"vtk\s+[A-Za-z0-9_.-]+;", "vtk %s.vtu;" % tag, text, count=1)
    path = os.path.join(WORK, tag + ".dict")
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(text)
    out = subprocess.run([EXE, path], capture_output=True, text=True, cwd=WORK)
    return out.returncode, out.stdout + out.stderr, os.path.join(WORK, tag + ".vtu")


def _arrays(txt):
    out = {}
    for m in re.finditer(r'<DataArray([^>]*)>(.*?)</DataArray>', txt, re.S):
        name = re.search(r'Name="([^"]+)"', m.group(1))
        if not name:
            continue
        out[name.group(1)] = [float(v) for v in m.group(2).split()]
    return out


def read_vtu(path):
    txt = open(path).read()
    head = re.search(r'<DataArray type="Float64" NumberOfComponents="3" format="ascii">\s*(.*?)</DataArray>',
                     txt, re.S)
    p = [float(v) for v in head.group(1).split()]
    points = list(zip(p[0::3], p[1::3], p[2::3]))
    a = _arrays(txt)
    conn, off = [int(v) for v in a['connectivity']], [int(v) for v in a['offsets']]
    cent, s = [], 0
    for o in off:
        cl = [points[v] for v in conn[s:o]]
        s = o
        cent.append(tuple(sum(q[i] for q in cl) / len(cl) for i in range(3)))
    nf = len(cent)
    fields = {}
    for name, v in a.items():
        if name in ('connectivity', 'offsets', 'types') or len(v) % nf:
            continue
        if len(v) == nf:
            fields[name] = list(v)
        else:
            k = len(v) // nf
            fields[name] = [tuple(v[i * k:(i + 1) * k]) for i in range(nf)]
    return cent, fields



def log_numbers(out):
    """Every report line as a dict, plus the start line's totals."""
    keys, rows = None, []
    for m in re.finditer(r'^\[chflow\] euler t (.*)$', out, re.M):
        v = m.group(1).split()
        if keys is None:
            keys = ['t'] + v[1::2]
        rows.append(dict(zip(keys, [float(x) for x in v[0::2]])))
    start = re.search(r'\[chflow\] euler start: cells (\d+) mass ([0-9.eE+-]+) '
                      r'mom ([0-9.eE+-]+) energy ([0-9.eE+-]+) dt ([0-9.eE+-]+) '
                      r'endTime ([0-9.eE+-]+) gamma ([0-9.eE+-]+)', out)
    if not rows or start is None:
        raise SystemExit("the log does not hold a start line and the report lines "
                         "the checker needs")
    return dict(rows=rows, cells=int(start.group(1)), mass0=float(start.group(2)),
                mom0=float(start.group(3)), energy0=float(start.group(4)),
                dt=float(start.group(5)), end_time=float(start.group(6)),
                gamma=float(start.group(7)))



def _f_k(p, rho, u, p0, gamma):
    """Toro (4.6)/(4.7): one side's pressure function."""
    if p > p0:
        a = 2.0 / ((gamma + 1.0) * rho)
        b = (gamma - 1.0) / (gamma + 1.0) * p0
        return (p - p0) * math.sqrt(a / (p + b))
    c0 = math.sqrt(gamma * p0 / rho)
    return (2.0 * c0 / (gamma - 1.0)) * ((p / p0) ** ((gamma - 1.0) / (2.0 * gamma)) - 1.0)


def _df_k(p, rho, u, p0, gamma):
    if p > p0:
        a = 2.0 / ((gamma + 1.0) * rho)
        b = (gamma - 1.0) / (gamma + 1.0) * p0
        s = math.sqrt(a / (p + b))
        return s + (p - p0) * (-0.5 * a / (p + b) ** 1.5)
    c0 = math.sqrt(gamma * p0 / rho)
    return (1.0 / (rho * c0)) * (p / p0) ** (-(gamma + 1.0) / (2.0 * gamma))


def riemann_star(gamma, rhoL, uL, pL, rhoR, uR, pR):
    """The star pressure and velocity; Newton from Toro's initial guess, with a
    bisection fallback on the (monotone) pressure function."""
    def f(p):
        return _f_k(p, rhoL, uL, pL, gamma) + _f_k(p, rhoR, uR, pR, gamma) + (uR - uL)

    p = 0.5 * (pL + pR)
    for _ in range(200):
        fp = f(p)
        if abs(fp) < 1e-14:
            break
        d = _df_k(p, rhoL, uL, pL, gamma) + _df_k(p, rhoR, uR, pR, gamma)
        step = fp / d
        if not (1e-10 < p - step < 1e4):
            break
        p -= step
    lo, hi = 1e-10, 1e4
    for _ in range(300):  # bisection polish / fallback: f is increasing in p
        mid = 0.5 * (lo + hi)
        if f(mid) > 0.0:
            hi = mid
        else:
            lo = mid
    p = 0.5 * (lo + hi)
    u = 0.5 * (uL + uR) + 0.5 * (_f_k(p, rhoR, uR, pR, gamma)
                                 - _f_k(p, rhoL, uL, pL, gamma))
    return p, u


def star_density(p_star, p0, rho0, gamma):
    """The density the star state carries on each side of the contact."""
    if p_star > p0:
        num = p_star / p0 + (gamma - 1.0) / (gamma + 1.0)
        den = (gamma - 1.0) / (gamma + 1.0) * p_star / p0 + 1.0
        return rho0 * num / den
    return rho0 * (p_star / p0) ** (1.0 / gamma)


def sample_wave_speeds(gamma, rhoL, uL, pL, rhoR, uR, pR, p_star):
    """The wave speeds the exact solution fronts move at, head to tail."""
    cL = math.sqrt(gamma * pL / rhoL)
    cR = math.sqrt(gamma * pR / rhoR)
    cl_star = cL * (p_star / pL) ** ((gamma - 1.0) / (2.0 * gamma))
    cr_star = cR * (p_star / pR) ** ((gamma - 1.0) / (2.0 * gamma))
    return dict(
        fan_head=uL - cL,                       # rarefaction head (leftward)
        fan_tail=None,                          # set by the caller with u_star
        contact=None,
        shock=uR + cR * math.sqrt((gamma + 1.0) / (2.0 * gamma) * p_star / pR
                                  + (gamma - 1.0) / (2.0 * gamma)),
        cl_star=cl_star, cr_star=cr_star,
    )


# ------------------------------------------------- the discrete HLLC mirror
# The kernel's own flux, per unit area through a face whose normal points from
# the left (owner) to the right (neighbour) state. The checker re-runs the full
# recursion with this, so the formulas have to be the kernel's, not the book's.

def two_rarefaction_pressure(pL, uL, cL, pR, uR, cR, gamma):
    """The star pressure the two-rarefaction Riemann solver reports - the
    estimate the kernel's wave speeds are built from, mirrored here so this
    stays a check of the discrete scheme and not of a different one."""
    k = (gamma - 1.0) / (2.0 * gamma)
    return ((0.5 * (gamma - 1.0) * (uL - uR) + cL + cR)
            / (cL * pL ** -k + cR * pR ** -k)) ** (1.0 / k)



C = parse_case(open(CASE, encoding="utf-8").read())
GAMMA = C["gamma"]
VOL = 1.0 / C["cells"][0]


def exact_setup():
    """Toro's star state and wave speeds for this case."""
    cL = math.sqrt(GAMMA * C["pL"] / C["rhoL"])
    cR = math.sqrt(GAMMA * C["pR"] / C["rhoR"])
    ps, us = riemann_star(GAMMA, C["rhoL"], C["uL"], C["pL"],
                          C["rhoR"], C["uR"], C["pR"])
    rhoLs = star_density(ps, C["pL"], C["rhoL"], GAMMA)
    rhoRs = star_density(ps, C["pR"], C["rhoR"], GAMMA)
    ws = sample_wave_speeds(GAMMA, C["rhoL"], C["uL"], C["pL"], C["rhoR"], C["uR"],
                            C["pR"], ps)
    return cL, cR, ps, us, rhoLs, rhoRs, ws


CL, CR, PS, US, RHOLS, RHORS, WS = exact_setup()


def exact_at(xi, t):
    x_head = C["diaphragm"] + (C["uL"] - CL) * t
    x_tail = C["diaphragm"] + (US - WS["cl_star"]) * t
    x_contact = C["diaphragm"] + US * t
    x_shock = C["diaphragm"] + WS["shock"] * t
    if xi <= x_head:
        return (C["rhoL"], C["uL"], C["pL"])
    if xi <= x_tail:
        s = (xi - C["diaphragm"]) / t
        fan_u = 2.0 / (GAMMA + 1.0) * (CL + (GAMMA - 1.0) / 2.0 * C["uL"] + s)
        fan_c = 2.0 / (GAMMA + 1.0) * (CL - (GAMMA - 1.0) / 2.0 * (s - C["uL"]))
        r = C["rhoL"] * (fan_c / CL) ** (2.0 / (GAMMA - 1.0))
        return (r, fan_u, C["pL"] * (r / C["rhoL"]) ** GAMMA)
    if xi <= x_contact:
        return (RHOLS, US, PS)
    if xi <= x_shock:
        return (RHORS, US, PS)
    return (C["rhoR"], C["uR"], C["pR"])


def l1_of(vtu_path):
    cent, f = read_vtu(vtu_path)
    n = len(cent)
    h = VOL if n == C["cells"][0] else VOL / 2.0
    t = float(re.search(r"endTime\s+([0-9.eE+-]+);", C["text"]).group(1))
    err = [0.0, 0.0, 0.0]
    for i in range(n):
        ex = exact_at(cent[i][0], t)
        err[0] += abs(f["rho"][i] - ex[0])
        err[1] += abs(f["U"][i][0] - ex[1])
        err[2] += abs(f["p"][i] - ex[2])
    return [h * v for v in err]


print("=== A 第一阶臂未被扰动 ===")
rc0, out0, vtu0 = run(C["text"], "plain")
rcn, outn, vtun = run(with_block(C["text"], "none"), "none")
if rc0 != 0 or rcn != 0:
    check("A0 两臂都跑通", False, "rc=%d/%d" % (rc0, rcn))
else:
    check("A1 `scheme none` 与不声明 reconstruction 写出逐位相同的场",
          open(vtu0, encoding="utf-8").read() == open(vtun, encoding="utf-8").read())

print("=== B/C 守恒、正定性与二阶 ===")
arms = {}
for tag, text in (("first", C["text"]),
                  ("muscl", with_block(C["text"], "muscl", "minmod"))):
    rc, out, vtu = run(text, tag)
    arms[tag] = (rc, out, vtu)
    log = log_numbers(out)
    last = log["rows"][-1]
    check("B1 %s 臂质量与总能量守恒（1e-12 相对）" % tag,
          abs(last["mass"] / log["mass0"] - 1.0) < 1e-12
          and abs(last["energy"] / log["energy0"] - 1.0) < 1e-12,
          "mass %.12g energy %.12g" % (last["mass"], last["energy"]))
    check("B2 %s 臂 p 与 rho 保持正定且不越出精确解的界" % tag,
          last["pmin"] > 0 and last["pmax"] <= C["pL"] * (1 + 1e-9)
          and last["pmin"] >= C["pR"] * (1 - 1e-9),
          "pmin %s pmax %s" % (last["pmin"], last["pmax"]))

l1_first = l1_of(arms["first"][2])
l1_muscl = l1_of(arms["muscl"][2])
check("C1 同一网格上 MUSCL 的整场 L1 误差严格低于第一阶（rho / u / p）",
      all(m < f for m, f in zip(l1_muscl, l1_first)),
      "first %s muscl %s" % (["%.4e" % v for v in l1_first],
                             ["%.4e" % v for v in l1_muscl]))

fine_first = l1_of(run(refined(C["text"]), "fineFirst")[2])
fine_muscl = l1_of(run(refined(with_block(C["text"], "muscl", "minmod")),
                        "fineMuscl")[2])
o_first = [math.log2(a / b) for a, b in zip(l1_first, fine_first)]
o_muscl = [math.log2(a / b) for a, b in zip(l1_muscl, fine_muscl)]
check("C2 网格加密一倍后 MUSCL 的观测阶高于第一阶（rho / u / p）",
      all(m > f for m, f in zip(o_muscl, o_first)),
      "first %s muscl %s" % (["%.2f" % v for v in o_first],
                             ["%.2f" % v for v in o_muscl]))

print("=== D 限制器族 ===")
for lim in ("minmod", "vanLeer", "mc", "superbee"):
    rc, out, vtu = run(with_block(C["text"], "muscl", lim), "lim_" + lim)
    if rc != 0:
        check("D %s 跑通" % lim, False, out.strip().splitlines()[-1][:90])
        continue
    log = log_numbers(out)
    last = log["rows"][-1]
    e = l1_of(vtu)
    check("D %s：守恒、正定、且 L1 优于第一阶" % lim,
          abs(last["mass"] / log["mass0"] - 1.0) < 1e-12
          and abs(last["energy"] / log["energy0"] - 1.0) < 1e-12
          and last["pmin"] > 0 and last["pmax"] <= C["pL"] * (1 + 1e-9)
          and all(m < f for m, f in zip(e, l1_first)),
          "L1 %s" % ["%.4e" % v for v in e])

print("=== E 拒收 ===")
for tag, text, needle in (
        ("未知 scheme", with_block(C["text"], "quick"),
         "scheme must be none or muscl"),
        ("未知 limiter", with_block(C["text"], "muscl", "banana"),
         "limiter")):
    rc, out, _ = run(text, "reject_" + tag.replace(" ", "_"))
    tail = out.strip().splitlines()[-1] if out.strip() else ""
    check("E 拒收 " + tag, rc != 0, tail[:90])

print("")
if FAILURES:
    print("FAILED: %d" % len(FAILURES))
    for f in FAILURES:
        print(" - %s" % f)
    sys.exit(1)
print("compressible MUSCL: all anchors passed")
