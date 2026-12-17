#!/usr/bin/env python3
"""Verify 5.501 S3: two-way partitioned elastic-wall FSI.

usage: check_fsi.py <chflow-3d-fsi> <fsi/case.dict>

The checker rebuilds in pure Python, from the case constants and the log:
  * the wall nodal load from the printed final wall-face pressures
      F_i = sum_faces (p_f - pRef) area_f max(0, 1 - |x_f - x_i|/h),
      q_i = F_i / h
    and compares it with the printed q;
  * the clamped Euler-Bernoulli beam solution of that load (five-point stencil,
    w_0 = w_n = 0, ghost nodes w_-1 = w_1, w_{n+1} = w_{n-1}, Gaussian
    elimination) and compares it with the printed w and the column residual;
  * the morphed top-wall geometry: face y = yTop + w(x_f) and the sloped-face
    area dx dz sqrt(1 + slope^2);
  * the domain volume change: finalVolume - initialVolume = dz * integral w dx
    (trapezoid, exact for the piecewise-linear beam interpolant);
  * the coupling history (first step equals the first beam deflection,
    deltas decreasing, final delta below tol) and the printed config;
  * a stiff-wall twin (EI x 1e6) must converge to an essentially rigid wall.
Malformed declarations and an unconverged coupling budget must fail.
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


def vec(text, key):
    m = re.search(r"\b" + key + r"\s*\(([^)]*)\)", text)
    return [float(v) for v in m.group(1).split()]


def parse_case(text):
    b = block(text, "block")
    cfg = dict(
        mn=vec(b, "min"), mx=vec(b, "max"),
        cells=[int(v) for v in vec(b, "cells")],
        nu=num(text, r"\bnu\s+(" + NUM + r")\s*;"),
    )
    f = block(text, "fsi")
    cfg.update(
        wall=re.search(r"\bwall\s+(\w+)\s*;", f).group(1),
        intervals=int(num(f, r"\bintervals\s+(" + NUM + r")\s*;")),
        EI=num(f, r"\bEI\s+(" + NUM + r")\s*;"),
        pRef=num(f, r"\bpRef\s+(" + NUM + r")\s*;", 0.0),
        relax=num(f, r"\brelax\s+(" + NUM + r")\s*;", 0.5),
        tol=num(f, r"\btol\s+(" + NUM + r")\s*;", 1e-8),
        maxIterations=int(num(f, r"\bmaxIterations\s+(" + NUM + r")\s*;", 10)),
    )
    return cfg


def solve_beam(n, L, EI, q):
    h = L / n
    m = n - 1
    coef = EI / h ** 4
    A = [[0.0] * (m + 1) for _ in range(m)]
    for i in range(1, n):
        row = i - 1
        for off, c in zip((-2, -1, 0, 1, 2), (1, -4, 6, -4, 1)):
            j = i + off
            if j == -1:
                j = 1
            elif j == n + 1:
                j = n - 1
            if j <= 0 or j >= n:
                continue
            A[row][j - 1] += coef * c
        A[row][m] = q[i]
    for col in range(m):
        piv = max(range(col, m), key=lambda r: abs(A[r][col]))
        A[col], A[piv] = A[piv], A[col]
        d = A[col][col]
        for r in range(col + 1, m):
            f = A[r][col] / d
            for j in range(col, m + 1):
                A[r][j] -= f * A[col][j]
    x = [0.0] * m
    for r in range(m - 1, -1, -1):
        s = A[r][m] - sum(A[r][j] * x[j] for j in range(r + 1, m))
        x[r] = s / A[r][r]
    w = [0.0] * (n + 1)
    for i in range(1, n):
        w[i] = x[i - 1]
    return w


def run(exe, work, text, name):
    path = os.path.join(work, name)
    with open(path, "w") as fh:
        fh.write(text)
    r = subprocess.run([exe, name], cwd=work, capture_output=True, text=True)
    return r, r.stdout + r.stderr


def parse_log(out):
    cfg = re.search(r"FSI config: wall (\w+) intervals (\d+) nodes (\d+) EI (" + NUM
                    + r") pRef (" + NUM + r") relax (" + NUM + r") tol (" + NUM
                    + r") maxIterations (\d+)", out)
    iters = []
    for m in re.finditer(r"FSI iter (\d+): flowIterations (\d+) maxQ (" + NUM
                         + r") maxW (" + NUM + r") maxDelta (" + NUM + r")", out):
        iters.append(dict(iter=int(m.group(1)), flowIterations=int(m.group(2)),
                          maxQ=float(m.group(3)), maxW=float(m.group(4)),
                          maxDelta=float(m.group(5))))
    conv = re.search(r"FSI converged: iterations (\d+) flowIterations (\d+) maxW ("
                     + NUM + r") maxDelta (" + NUM + r")", out)
    mesh = re.search(r"FSI mesh: cells (\d+) initialVolume (" + NUM
                     + r") finalVolume (" + NUM + r") x0 (" + NUM + r") length ("
                     + NUM + r") yBottom (" + NUM + r") yTop (" + NUM + r")", out)
    faces = []
    for m in re.finditer(r"FSI face (\d+): x (" + NUM + r") y (" + NUM
                         + r") area (" + NUM + r") p (" + NUM + r")", out):
        faces.append(dict(i=int(m.group(1)), x=float(m.group(2)), y=float(m.group(3)),
                          area=float(m.group(4)), p=float(m.group(5))))
    beam = []
    for m in re.finditer(r"FSI beam (\d+): x (" + NUM + r") w (" + NUM
                         + r") q (" + NUM + r")", out):
        beam.append(dict(i=int(m.group(1)), x=float(m.group(2)), w=float(m.group(3)),
                         q=float(m.group(4))))
    return cfg, iters, conv, mesh, faces, beam


def verify_run(work, text, cfg, label, stiff=False):
    r, out = run(EXE, work, text, label + ".dict")
    check(label + " runs", r.returncode == 0, out[-500:])
    if r.returncode != 0:
        return
    clog, iters, conv, mesh, faces, beam = parse_log(out)
    check(label + " config line", clog is not None)
    if not clog:
        return
    n = cfg["intervals"]
    check(label + " config wall", clog.group(1) == cfg["wall"])
    check(label + " config intervals", int(clog.group(2)) == n)
    check(label + " config nodes", int(clog.group(3)) == n + 1)
    close(label + " config EI", float(clog.group(4)), cfg["EI"], 1e-12, 1e-15)
    close(label + " config pRef", float(clog.group(5)), cfg["pRef"], 1e-12, 1e-15)
    close(label + " config relax", float(clog.group(6)), cfg["relax"], 1e-12, 1e-15)
    close(label + " config tol", float(clog.group(7)), cfg["tol"], 1e-12, 1e-18)
    check(label + " config maxIterations", int(clog.group(8)) == cfg["maxIterations"])

    check(label + " converged", conv is not None)
    if not conv:
        return
    used = int(conv.group(1))
    check(label + " iterations within budget", 1 <= used <= cfg["maxIterations"], used)
    check(label + " iter lines", [it["iter"] for it in iters] == list(range(1, used + 1)))
    check(label + " flow converged each iter", all(it["flowIterations"] >= 1 for it in iters))
    check(label + " deltas decreasing",
          all(b["maxDelta"] < a["maxDelta"] for a, b in zip(iters[:-1], iters[1:])) or
          (len(iters) == 1))
    check(label + " final delta within tol", iters[-1]["maxDelta"] <= cfg["tol"],
          iters[-1]["maxDelta"])
    close(label + " first delta = first deflection", iters[0]["maxDelta"],
          iters[0]["maxW"], 1e-9, 1e-14)
    close(label + " converged maxDelta", float(conv.group(4)), iters[-1]["maxDelta"],
          1e-9, 1e-14)

    nr, nt, nz = cfg["cells"]
    x0, x1 = cfg["mn"][0], cfg["mx"][0]
    y0, y1 = cfg["mn"][1], cfg["mx"][1]
    zspan = cfg["mx"][2] - cfg["mn"][2]
    L = x1 - x0
    check(label + " mesh cells", int(mesh.group(1)) == nr * nt * nz)
    v0 = float(mesh.group(2))
    v1 = float(mesh.group(3))
    close(label + " initial volume", v0, (x1 - x0) * (y1 - y0) * zspan, 1e-10, 1e-14)
    close(label + " mesh x0", float(mesh.group(4)), x0, 1e-12, 1e-14)
    close(label + " mesh length", float(mesh.group(5)), L, 1e-12, 1e-14)
    close(label + " mesh yBottom", float(mesh.group(6)), y0, 1e-12, 1e-14)
    close(label + " mesh yTop", float(mesh.group(7)), y1, 1e-12, 1e-14)

    check(label + " beam nodes", len(beam) == n + 1 and
          [b["i"] for b in beam] == list(range(n + 1)))
    if len(beam) != n + 1:
        return
    h = L / n
    w = [b["w"] for b in beam]
    q = [b["q"] for b in beam]
    close(label + " w at x0", w[0], 0.0, 0.0, 1e-14)
    close(label + " w clamped at end", w[-1], 0.0, 0.0, 1e-14)
    for i in range(n + 1):
        close(label + " node x %d" % i, beam[i]["x"], x0 + i * h, 1e-9, 1e-11)
    maxw = max(abs(v) for v in w)
    close(label + " converged maxW", float(conv.group(3)), maxw, 1e-9, 1e-14)

    # wall load from the printed face pressures
    check(label + " wall face lines", len(faces) == nr and
          [f["i"] for f in faces] == list(range(nr)))
    dx = L / nr
    q_expected = [0.0] * (n + 1)
    for f in faces:
        load = (f["p"] - cfg["pRef"]) * f["area"]
        for i in range(n + 1):
            N = 1.0 - abs(f["x"] - (x0 + i * h)) / h
            if N > 0:
                q_expected[i] += load * N
    q_expected = [v / h for v in q_expected]
    for i in range(n + 1):
        close(label + " q %d" % i, q[i], q_expected[i], 1e-9, 1e-14)
    # beam solution of that load
    w_expected = solve_beam(n, L, cfg["EI"], q)
    for i in range(n + 1):
        close(label + " w %d" % i, w[i], w_expected[i], 1e-9, 1e-14)
    # discrete beam residual
    coef = cfg["EI"] / h ** 4
    res = 0.0
    for i in range(1, n):
        wm2 = w[i - 2] if i - 2 >= 0 else w[1]
        wm1 = w[i - 1]
        wp1 = w[i + 1]
        wp2 = w[i + 2] if i + 2 <= n else w[n - 1]
        res = max(res, abs(coef * (wm2 - 4 * wm1 + 6 * w[i] - 4 * wp1 + wp2) - q[i]))
    check(label + " beam residual", res < 1e-9 * max(1.0, max(abs(v) for v in q)),
          res)

    # morphed wall geometry and pressure sanity
    for f in faces:
        close(label + " face %d x" % f["i"], f["x"], x0 + (f["i"] + 0.5) * dx, 1e-9, 1e-12)
        # w(x) piecewise linear on the beam nodes
        s = (f["x"] - x0) / L * n
        i0 = min(int(math.floor(s)), n - 1)
        frac = s - i0
        wf = w[i0] * (1 - frac) + w[i0 + 1] * frac
        close(label + " face %d y" % f["i"], f["y"], y1 + wf, 0.0, 1e-9)
        slope = (w[i0 + 1] - w[i0]) / h
        area = dx * zspan * math.sqrt(1.0 + slope * slope)
        close(label + " face %d area" % f["i"], f["area"], area, 1e-6, 1e-12)
    ps = [f["p"] for f in faces]
    check(label + " pressure falls along channel", ps[0] > ps[-1] + 1e-4,
          "%g .. %g" % (ps[0], ps[-1]))
    check(label + " pressure monotone", all(a >= b - 1e-10 for a, b in zip(ps[:-1], ps[1:])))

    # volume change from the piecewise-linear deflection
    trap = sum(0.5 * (w[i] + w[i + 1]) * h for i in range(n))
    close(label + " volume change", v1 - v0, zspan * trap, 1e-9, 1e-13)

    if stiff:
        check(label + " stiff wall nearly rigid", maxw < 1e-8, maxw)
        check(label + " stiff volume change tiny", abs(v1 - v0) < 1e-9, v1 - v0)


def verify_rejects(work, text):
    def reject(label, new_text, needle):
        r, out = run(EXE, work, new_text, "reject.dict")
        check("reject " + label, r.returncode != 0 and needle in out,
              "rc=%d %s" % (r.returncode, out.strip()[-200:]))

    reject("missing fsi",
           re.sub(r"fsi\s*\{[^}]*\}", "", text, count=1, flags=re.S),
           "needs an fsi{} declaration")
    reject("two intervals", text.replace("intervals 12;", "intervals 2;", 1),
           "intervals must be at least 3")
    reject("zero EI", text.replace("EI 0.002;", "EI 0;", 1),
           "EI must be finite and positive")
    reject("zero relax", text.replace("relax 0.5;", "relax 0;", 1),
           "relax must be in (0, 1]")
    reject("zero tol", text.replace("tol 1e-9;", "tol 0;", 1),
           "tol must be positive")
    reject("zero iterations", text.replace("maxIterations 20;", "maxIterations 0;", 1),
           "maxIterations must be >= 1")
    reject("unknown wall", text.replace("wall top;", "wall nosuch;", 1),
           "no patch named 'nosuch'")
    reject("unconverged budget",
           text.replace("maxIterations 20;", "maxIterations 2;", 1),
           "coupling did not reach tol")


def main():
    work = tempfile.mkdtemp(prefix="chflow_fsi_")
    with open(CASE) as fh:
        text = fh.read()
    cfg = parse_case(text)
    verify_run(work, text, cfg, "coupled")
    stiff_text = text.replace("EI 0.002;", "EI 2000.0;", 1)
    verify_run(work, stiff_text, parse_case(stiff_text), "stiff", stiff=True)
    verify_rejects(work, text)
    if fails:
        print("FAILED %d of %d checks:" % (len(fails), total))
        for f in fails[:40]:
            print("  -", f)
        sys.exit(1)
    print("check_fsi: all %d checks passed" % total)


if __name__ == "__main__":
    main()
