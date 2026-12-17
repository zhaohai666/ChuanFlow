#!/usr/bin/env python3
"""Verify 5.501 S2: overset / chimera hole cutting and fringe interpolation.

usage: check_overset.py <chflow-3d-overset> <overset/case.dict>

The checker rebuilds the background cell centres and the annular component
cell centroids from the case geometry:
    rho_i = (2/3) cos(pi/nt) (r_i^2 + r_i r_{i+1} + r_{i+1}^2)/(r_i + r_{i+1})
    centre(i,k,l) = centre + rho_i (cos((k+1/2) 2pi/nt), sin(...)), z mid
and re-derives:
  * the exact set of blanked background cells (r < holeRadius inside the
    component z-range) and fringe component cells (rho > holeRadius);
  * for every reported step the rotated fringe centres, the trilinear stencil
    in the structured box (indices + weights), the interpolated value from the
    analytic background field and the exact field value there;
  * the per-step maxErr and the mesh/blanked/fringe counts.
The base case has a linear field (trilinear exact to roundoff); a quadratic
twin must still match the trilinear prediction while the exact-value error is
nonzero. Malformed blocks are refused.
"""
import math
import os
import re
import subprocess
import sys
import tempfile

if len(sys.argv) != 3:
    raise SystemExit(__doc__)
EXE = os.path.abspath(sys.argv[1])
CASE = os.path.abspath(sys.argv[2])
NUM = r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?"
TWO_PI = 2.0 * math.pi

fails = []
total = 0


def check(name, ok, detail=""):
    global total
    total += 1
    if not ok:
        fails.append(("%s %s" % (name, detail)).strip())


def close(name, got, want, rtol=1e-9, atol=1e-12):
    ok = abs(got - want) <= atol + rtol * abs(want)
    check(name, ok, "got %.12g want %.12g" % (got, want))


def block(text, name):
    m = re.search(r"\b" + re.escape(name) + r"\s*\{", text)
    if not m:
        raise SystemExit("missing %s{} block" % name)
    depth, i = 1, m.end()
    while i < len(text) and depth:
        if text[i] == "{":
            depth += 1
        elif text[i] == "}":
            depth -= 1
        i += 1
    return text[m.end():i - 1]


def num(text, pattern, default=None):
    m = re.search(pattern, text)
    if not m:
        if default is not None:
            return default
        raise SystemExit("cannot read %r" % pattern)
    return float(m.group(1))


def vec_num(text, key):
    m = re.search(r"\b" + key + r"\s*\(([^)]*)\)", text)
    return [float(v) for v in m.group(1).split()]


def parse_case(text):
    o = block(text, "overset")
    cfg = dict(
        holeRadius=num(o, r"\bholeRadius\s+(" + NUM + r")\s*;"),
        omega=num(o, r"\bomega\s+(" + NUM + r")\s*;"),
        dt=num(o, r"\bdt\s+(" + NUM + r")\s*;"),
        steps=int(num(o, r"\bsteps\s+(" + NUM + r")\s*;")),
        reportEvery=int(num(o, r"\breportEvery\s+(" + NUM + r")\s*;")),
        centre=vec_num(o, "centre"),
    )
    bg = block(o, "background")
    cfg["bgMin"] = vec_num(bg, "min")
    cfg["bgMax"] = vec_num(bg, "max")
    cfg["bgCells"] = [int(v) for v in vec_num(bg, "cells")]
    comp = block(o, "component")
    cfg["compR"] = vec_num(comp, "r")
    cfg["compZ"] = vec_num(comp, "z")
    cfg["compCells"] = [int(v) for v in vec_num(comp, "cells")]
    f = block(o, "field")
    keys = ("a", "bx", "by", "bz", "qxx", "qyy", "qzz", "qxy")
    cfg["poly"] = {k: num(f, r"\b" + k + r"\s+(" + NUM + r")\s*;", 0.0) for k in keys}
    return cfg


def poly_at(poly, p):
    x, y, z = p
    return (poly["a"] + poly["bx"] * x + poly["by"] * y + poly["bz"] * z
            + poly["qxx"] * x * x + poly["qyy"] * y * y + poly["qzz"] * z * z
            + poly["qxy"] * x * y)


def bg_cell_centre(cfg, i, j, k):
    mn, mx, n = cfg["bgMin"], cfg["bgMax"], cfg["bgCells"]
    return [mn[a] + (mx[a] - mn[a]) * (idx + 0.5) / n[a]
            for a, idx in enumerate((i, j, k))]


def comp_radius(cfg, i):
    r0 = cfg["compR"][0] + (cfg["compR"][1] - cfg["compR"][0]) * i / cfg["compCells"][0]
    r1 = cfg["compR"][0] + (cfg["compR"][1] - cfg["compR"][0]) * (i + 1) / cfg["compCells"][0]
    nt = cfg["compCells"][1]
    return (2.0 / 3.0) * math.cos(math.pi / nt) * (r0 * r0 + r0 * r1 + r1 * r1) / (r0 + r1)


def comp_cell_centre(cfg, i, k, l, angle=0.0):
    nr, nt, nz = cfg["compCells"]
    rho = comp_radius(cfg, i)
    dx = rho * math.cos((k + 0.5) * TWO_PI / nt + angle)
    dy = rho * math.sin((k + 0.5) * TWO_PI / nt + angle)
    z = cfg["compZ"][0] + (cfg["compZ"][1] - cfg["compZ"][0]) * (l + 0.5) / nz
    return [cfg["centre"][0] + dx, cfg["centre"][1] + dy, z]


def trilinear(cfg, p):
    mn, mx, n = cfg["bgMin"], cfg["bgMax"], cfg["bgCells"]
    for a in range(3):
        if p[a] < mn[a] - 1e-9 or p[a] > mx[a] + 1e-9:
            raise SystemExit("fringe point outside background box")
    i0, w = [], []
    for a in range(3):
        d = (mx[a] - mn[a]) / n[a]
        s = (p[a] - mn[a]) / d - 0.5
        if n[a] == 1:
            i0.append(0)
            w.append([1.0, 0.0])
            continue
        s = max(0.0, min(s, n[a] - 1 - 1e-12))
        j = int(math.floor(s))
        j = max(0, min(j, n[a] - 2))
        f = max(0.0, min(1.0, s - j))
        i0.append(j)
        w.append([1.0 - f, f])
    cells, weights = [], []
    for c in range(2):
        z = i0[2] + c if n[2] > 1 else 0
        z = min(z, n[2] - 1)
        for b in range(2):
            y = i0[1] + b if n[1] > 1 else 0
            y = min(y, n[1] - 1)
            for a in range(2):
                x = i0[0] + a if n[0] > 1 else 0
                x = min(x, n[0] - 1)
                cells.append(x + n[0] * (y + n[1] * z))
                weights.append(w[0][a] * w[1][b] * w[2][c])
    return cells, weights


def run(exe, work, text, name):
    path = os.path.join(work, name)
    with open(path, "w") as fh:
        fh.write(text)
    r = subprocess.run([exe, name], cwd=work, capture_output=True, text=True)
    return r, r.stdout + r.stderr


def parse_log(out):
    mesh = re.search(r"OVERSET mesh: bgCells (\d+) compCells (\d+) blanked (\d+) "
                     r"active (\d+) fringe (\d+)", out)
    blank = re.search(r"OVERSET blanked:([^\n]*)", out)
    fringe = re.search(r"OVERSET fringeCells:([^\n]*)", out)
    steps = {}
    for m in re.finditer(r"OVERSET step (\d+): t (" + NUM + r") angle (" + NUM
                         + r") fringe (\d+) maxErr (" + NUM + r")", out):
        steps[int(m.group(1))] = dict(t=float(m.group(2)), angle=float(m.group(3)),
                                      fringe=int(m.group(4)), maxErr=float(m.group(5)))
    cells = {}
    for m in re.finditer(r"OVERSET cell (\d+) (\d+): x \((" + NUM + r") (" + NUM
                         + r") (" + NUM + r")\) donor (\d+) value (" + NUM
                         + r") exact (" + NUM + r")", out):
        cells[(int(m.group(1)), int(m.group(2)))] = dict(
            x=[float(m.group(3)), float(m.group(4)), float(m.group(5))],
            donor=int(m.group(6)), value=float(m.group(7)), exact=float(m.group(8)))
    return mesh, blank, fringe, steps, cells


def verify_run(work, text, cfg, label, expect_linear):
    r, out = run(EXE, work, text, label + ".dict")
    check(label + " runs", r.returncode == 0, out[-400:])
    if r.returncode != 0:
        return
    mesh, blank, fringe, steps, cells = parse_log(out)
    check(label + " mesh line", mesh is not None)
    if not mesh:
        return
    nr, nt, nz = cfg["compCells"]
    bgN = cfg["bgCells"]
    check(label + " bg cells", int(mesh.group(1)) == bgN[0] * bgN[1] * bgN[2])
    check(label + " comp cells", int(mesh.group(2)) == nr * nt * nz)

    # blanked set from the background cell centres
    exp_blank = []
    for k in range(bgN[2]):
        for j in range(bgN[1]):
            for i in range(bgN[0]):
                c = bg_cell_centre(cfg, i, j, k)
                rr = math.hypot(c[0] - cfg["centre"][0], c[1] - cfg["centre"][1])
                if rr < cfg["holeRadius"] and cfg["compZ"][0] <= c[2] <= cfg["compZ"][1]:
                    exp_blank.append(i + bgN[0] * (j + bgN[1] * k))
    got_blank = [int(v) for v in blank.group(1).split()] if blank else []
    check(label + " blanked set", got_blank == sorted(exp_blank),
          "got %d want %d" % (len(got_blank), len(exp_blank)))
    check(label + " blanked count", int(mesh.group(3)) == len(exp_blank))

    # fringe set from the annular centroids
    exp_fringe = []
    for l in range(nz):
        for k in range(nt):
            for i in range(nr):
                if comp_radius(cfg, i) > cfg["holeRadius"]:
                    exp_fringe.append(i + nr * (k + nt * l))
    got_fringe = [int(v) for v in fringe.group(1).split()] if fringe else []
    check(label + " fringe set", got_fringe == sorted(exp_fringe),
          "got %s want %s" % (got_fringe[:4], sorted(exp_fringe)[:4]))
    check(label + " fringe count", int(mesh.group(5)) == len(exp_fringe))
    check(label + " active count", int(mesh.group(4)) == bgN[0] * bgN[1] * bgN[2]
          - len(exp_blank))

    rep = sorted(set([0] + [s for s in range(1, cfg["steps"] + 1)
                            if s % cfg["reportEvery"] == 0 or s == cfg["steps"]]))
    check(label + " reported steps", sorted(steps.keys()) == rep)
    for st in rep:
        if st not in steps:
            continue
        line = steps[st]
        angle = cfg["omega"] * cfg["dt"] * st
        close(label + " step %d time" % st, line["t"], st * cfg["dt"], 1e-12, 1e-14)
        close(label + " step %d angle" % st, line["angle"], angle, 1e-12, 1e-14)
        check(label + " step %d fringe count" % st, line["fringe"] == len(exp_fringe))
        max_err = 0.0
        seen = 0
        for l in range(nz):
            for k in range(nt):
                for i in range(nr):
                    if comp_radius(cfg, i) <= cfg["holeRadius"]:
                        continue
                    cell = i + nr * (k + nt * l)
                    if (st, cell) not in cells:
                        check(label + " step %d missing cell %d" % (st, cell), False)
                        continue
                    seen += 1
                    row = cells[(st, cell)]
                    want_x = comp_cell_centre(cfg, i, k, l, angle)
                    for a in range(3):
                        close(label + " step %d cell %d x%d" % (st, cell, a),
                              row["x"][a], want_x[a], 1e-9, 1e-11)
                    scells, sweights = trilinear(cfg, want_x)
                    check(label + " step %d cell %d donor" % (st, cell),
                          row["donor"] == scells[0],
                          "got %d want %d" % (row["donor"], scells[0]))
                    val = 0.0
                    for sc, sw in zip(scells, sweights):
                        idx = sc
                        ix = idx % bgN[0]
                        iy = (idx // bgN[0]) % bgN[1]
                        iz = idx // (bgN[0] * bgN[1])
                        val += sw * poly_at(cfg["poly"], bg_cell_centre(cfg, ix, iy, iz))
                    close(label + " step %d cell %d value" % (st, cell),
                          row["value"], val, 1e-9, 1e-11)
                    exact = poly_at(cfg["poly"], want_x)
                    close(label + " step %d cell %d exact" % (st, cell),
                          row["exact"], exact, 1e-9, 1e-11)
                    max_err = max(max_err, abs(row["value"] - exact))
        check(label + " step %d cells" % st, seen == len(exp_fringe))
        close(label + " step %d maxErr" % st, line["maxErr"], max_err, 0.0, 1e-9)
        if expect_linear:
            check(label + " step %d linear exact" % st, line["maxErr"] < 1e-12,
                  line["maxErr"])
        else:
            check(label + " step %d quadratic error nonzero" % st, line["maxErr"] > 1e-8,
                  line["maxErr"])


def verify_rejects(work, text):
    def reject(label, new_text, needle):
        r, out = run(EXE, work, new_text, "reject.dict")
        check("reject " + label, r.returncode != 0 and needle in out,
              "rc=%d %s" % (r.returncode, out.strip()[-180:]))

    reject("zero holeRadius",
           text.replace("holeRadius 0.26;", "holeRadius 0;", 1),
           "holeRadius must be finite and positive")
    reject("zero dt", text.replace("dt 0.01;", "dt 0;", 1), "dt must be positive")
    reject("zero reportEvery",
           text.replace("reportEvery 5;", "reportEvery 0;", 1),
           "reportEvery must be >= 1")
    reject("missing field", re.sub(r"field\s*\{[^}]*\}", "", text, count=1, flags=re.S),
           "needs a field{} block")
    reject("field without a", text.replace("        a 1.0;\n", "", 1),
           "overset field: needs a")
    reject("bad annulus",
           text.replace("r (0.15 0.35);", "r (0.35 0.15);", 1),
           "needs 0 < r0 < r1")
    reject("bad background cells",
           text.replace("cells (20 16 2);", "cells (20 16);", 1),
           "min/max/cells need three values each")


def main():
    work = tempfile.mkdtemp(prefix="chflow_overset_")
    with open(CASE) as fh:
        text = fh.read()
    cfg = parse_case(text)
    verify_run(work, text, cfg, "linear", True)
    quad = text.replace("qxx 0;", "qxx 1.0;", 1).replace("qxy 0;", "qxy 0.5;", 1)
    cfg_q = parse_case(quad)
    verify_run(work, quad, cfg_q, "quadratic", False)
    verify_rejects(work, text)
    if fails:
        print("FAILED %d of %d checks:" % (len(fails), total))
        for f in fails[:40]:
            print("  -", f)
        sys.exit(1)
    print("check_overset: all %d checks passed" % total)


if __name__ == "__main__":
    main()
