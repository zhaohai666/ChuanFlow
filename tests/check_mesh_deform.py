#!/usr/bin/env python3
"""Pure-stdlib independent checker for chflow-3d-mesh-deform (5.600 MESHDEFORM)."""
import math
import os
import subprocess
import sys
import tempfile

EXE, CASE = sys.argv[1], sys.argv[2]
checks = 0
def ok(cond, msg):
    global checks
    checks += 1
    if not cond:
        raise SystemExit("FAIL: " + msg)

def run_text(text):
    fd, path = tempfile.mkstemp(suffix=".dict"); os.close(fd)
    try:
        open(path, "w").write(text)
        r = subprocess.run([EXE, path], capture_output=True, text=True, timeout=30)
        return r.returncode, r.stdout + r.stderr
    finally:
        os.unlink(path)

def parse(out):
    res = {}
    for line in out.splitlines():
        if line.startswith("meshDeform:"):
            t = line[len("meshDeform:"):].split()
            for i in range(0, len(t) - 1, 2):
                try: res[t[i]] = float(t[i + 1])
                except ValueError: pass
    return res

def python_mesh(nx, ny, lx, ly, mode, amp, iters, omega):
    npx, npy = nx + 1, ny + 1
    ux = [0.0] * (npx * npy); uy = [0.0] * (npx * npy)
    idx = lambda i, j: j * npx + i
    dx, dy = lx / nx, ly / ny
    for j in range(npy):
        for i in range(npx):
            if not (i == 0 or i == nx or j == 0 or j == ny): continue
            x = i * dx
            if mode == "translate": ux[idx(i, j)] = amp
            elif mode == "shear": uy[idx(i, j)] = amp * x / lx
            elif j == ny: uy[idx(i, j)] = amp * math.sin(math.pi * x / lx)
    for _ in range(iters):
        nux = ux[:]; nuy = uy[:]
        for j in range(1, ny):
            for i in range(1, nx):
                c = idx(i, j)
                ax = .25 * (ux[idx(i-1,j)] + ux[idx(i+1,j)] + ux[idx(i,j-1)] + ux[idx(i,j+1)])
                ay = .25 * (uy[idx(i-1,j)] + uy[idx(i+1,j)] + uy[idx(i,j-1)] + uy[idx(i,j+1)])
                nux[c] = (1 - omega) * ux[c] + omega * ax
                nuy[c] = (1 - omega) * uy[c] + omega * ay
        ux, uy = nux, nuy
    return ux, uy, idx

base = open(CASE).read()
r = subprocess.run([EXE, CASE], capture_output=True, text=True, timeout=30)
out = r.stdout + r.stderr
ok(r.returncode == 0 and "meshDeform fatal" not in out, "base exits cleanly")
m = parse(out)
for k in ("nx","ny","lx","ly","amplitude","iterations","omega","maxDisp","meanDisp","centerX","centerY","maxResidual","minScaledJacobian","minCellArea","totalArea","exactArea","areaError"):
    ok(k in m, "field " + k)
ok(m["nx"] == 8 and m["ny"] == 6 and m["iterations"] == 5000, "base echo")
ok(max(m["maxResidual"], abs(m["areaError"])) < 1e-9, "converged residual and enclosed area")
ok(0.0 < m["minCellArea"] < m["totalArea"] / 48 + 1e-9, "positive cell area")
ok(0.9 < m["minScaledJacobian"] < 1.0, "quality in (0.9,1)")
ok(m["maxDisp"] > m["meanDisp"] > 0, "bump interior displacement nonuniform")
ok(abs(m["centerX"]) < 1e-12, "bump center x zero")
ok(m["centerY"] > 0, "bump center lifts")

# independent Python Jacobi matches base
ux, uy, idx = python_mesh(8, 6, 1.0, 1.0, "bump", 0.1, 5000, 1.0)
mid = idx(4, 3)
ok(abs(ux[mid] - m["centerX"]) < 1e-10, "python centerX match")
ok(abs(uy[mid] - m["centerY"]) < 1e-10, "python centerY match")
md = max(math.hypot(ux[idx(i,j)], uy[idx(i,j)]) for j in range(1,6) for i in range(1,8))
ok(abs(md - m["maxDisp"]) < 1e-10, "python maxDisp match")
# python shoelace polygon area (outer boundary)
poly = []
for i in range(9): poly.append((i*0.125, 1.0 + 0.1*math.sin(math.pi*i*0.125/1.0)))
for j in range(5,-1,-1): poly.append((1.0, j/6.0))
for i in range(7,-1,-1): poly.append((i*0.125, 0.0))
for j in range(1,6): poly.append((0.0, j/6.0))
A = 0.5*sum(poly[k][0]*poly[(k+1)%len(poly)][1]-poly[(k+1)%len(poly)][0]*poly[k][1] for k in range(len(poly)))
ok(abs(abs(A) - m["totalArea"]) < 1e-10, "python boundary shoelace area")

# shear: exact linear field, unit area, analytic minimum sin angle
rc, out = run_text(base.replace("mode bump", "mode shear"))
ms = parse(out)
ok(rc == 0, "shear exits 0")
ok(abs(ms["centerY"] - 0.05) < 1e-11 and abs(ms["centerX"]) < 1e-12, "shear linear center")
ok(abs(ms["maxResidual"]) < 1e-11 and abs(ms["areaError"]) < 1e-12, "shear residual/area")
ok(abs(ms["minScaledJacobian"] - 1 / math.sqrt(1 + 0.1**2)) < 1e-9, "shear analytic min sin angle")
ok(abs(ms["totalArea"] - 1.0) < 1e-12, "shear preserves area")

# translate: rigid motion
rc, out = run_text(base.replace("mode bump", "mode translate").replace("amplitude 0.1", "amplitude 0.25"))
mt = parse(out)
ok(rc == 0, "translate exits 0")
ok(abs(mt["centerX"] - 0.25) < 1e-11 and abs(mt["centerY"]) < 1e-12, "translate rigid displacement")
ok(abs(mt["minScaledJacobian"] - 1) < 1e-12 and abs(mt["areaError"]) < 1e-12, "translate quality/area")
ok(abs(mt["maxResidual"]) < 1e-11, "translate residual")

# bump amplitude 0: undeformed quality
rc, out = run_text(base.replace("amplitude 0.1", "amplitude 0.0"))
m0 = parse(out)
ok(rc == 0 and m0["maxDisp"] == 0 and abs(m0["maxResidual"]) < 1e-12, "zero amplitude static")
ok(abs(m0["minScaledJacobian"] - 1) < 1e-12 and abs(m0["totalArea"] - 1) < 1e-12, "zero amplitude unit quality")

# negative amplitude mirrors y displacement and quality/area
rc, out = run_text(base.replace("amplitude 0.1", "amplitude -0.1"))
mn = parse(out)
ok(rc == 0, "negative amplitude exits 0")
ok(abs(mn["centerY"] + m["centerY"]) < 1e-9, "negative bump mirrors centerY")
ok(abs(mn["maxDisp"] - m["maxDisp"]) < 1e-9 and abs(mn["minScaledJacobian"] - m["minScaledJacobian"]) < 1e-9, "negative bump preserves quality")
ok(abs(mn["totalArea"] + m["totalArea"] - 2.0) < 1e-9, "negative bump mirrored area")

# under-relaxed finite iterations matches independent Python
rc, out = run_text(base.replace("iterations 5000", "iterations 100").replace("omega 1.0", "omega 0.7"))
mp = parse(out)
ux2, uy2, idx2 = python_mesh(8, 6, 1.0, 1.0, "bump", 0.1, 100, 0.7)
ok(rc == 0, "partial arm exits 0")
ok(abs(mp["centerY"] - uy2[idx2(4,3)]) < 1e-11 and abs(mp["centerX"] - ux2[idx2(4,3)]) < 1e-11, "partial Jacobi matches Python")
ok(mp["maxResidual"] > 1e-7, "partial arm retains residual")
ok(mp["centerY"] < m["centerY"], "partial arm lags converged lift")

# more iterations reduce residual (100 -> 1000)
rc, out = run_text(base.replace("iterations 5000", "iterations 1000"))
mq = parse(out)
ok(rc == 0 and mq["maxResidual"] <= mp["maxResidual"] and mq["maxResidual"] < 1e-9, "more iterations reduce residual")

# larger amplitude keeps positive mesh area/Jacobian up to tested level
rc, out = run_text(base.replace("amplitude 0.1", "amplitude 0.3"))
ml = parse(out)
ok(rc == 0 and ml["minCellArea"] > 0 and ml["minScaledJacobian"] > 0, "large bump remains valid")
ok(ml["minScaledJacobian"] < m["minScaledJacobian"], "large bump degrades quality")

# refusals
bad = [
    ("", "missing block"),
    ("meshDeform { nx 8; }", "missing keys"),
    (base.replace("mode bump;", ""), "missing mode"),
    (base.replace("mode bump", "mode stretch"), "bad mode"),
    (base.replace("nx 8;", ""), "missing nx"),
    (base.replace("nx 8", "nx 1"), "nx too small"),
    (base.replace("nx 8", "nx 0"), "nx zero"),
    (base.replace("nx 8", "nx 201"), "nx too large"),
    (base.replace("nx 8", "nx 8.5"), "nx fractional"),
    (base.replace("ny 6", "ny 1"), "ny too small"),
    (base.replace("lx 1.0", "lx 0"), "lx zero"),
    (base.replace("ly 1.0", "ly -1"), "ly negative"),
    (base.replace("iterations 5000", "iterations -1"), "iterations negative"),
    (base.replace("iterations 5000", "iterations 1.5"), "iterations fractional"),
    (base.replace("iterations 5000", "iterations 1e7"), "iterations too large"),
    (base.replace("omega 1.0", "omega 0"), "omega zero"),
    (base.replace("omega 1.0", "omega 1.2"), "omega > 1"),
    (base.replace("omega 1.0", "omega -0.5"), "omega negative"),
    (base.replace("omega 1.0;", "omega 1.0; bogus 3;"), "unknown key"),
]
for txt, label in bad:
    rc, out = run_text(txt)
    ok(rc != 0 and "meshDeform fatal" in out, "reject " + label)
print("verify.meshDeform: %d checks, %d rejections" % (checks, len(bad)))
