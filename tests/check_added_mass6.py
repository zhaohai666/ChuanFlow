#!/usr/bin/env python3
"""5.605 MASS6 independent pure-stdlib checker for chflow-3d-added-mass6."""
import math, subprocess, sys, tempfile, os

EXE, BASE = sys.argv[1], sys.argv[2]
PI = math.pi
checks = refusals = 0
fails = []

def ok(cond, msg):
    global checks
    checks += 1
    if not cond:
        fails.append(msg)

def close(a, b, rel=2e-7, abs_=1e-10):
    return abs(a - b) <= max(abs_, rel * max(abs(a), abs(b)))

def run(text):
    fd, path = tempfile.mkstemp(suffix='.dict')
    try:
        with os.fdopen(fd, 'w') as f:
            f.write(text)
        p = subprocess.run([EXE, path], capture_output=True, text=True)
        return p.returncode, p.stdout, p.stderr
    finally:
        os.unlink(path)

def parse(out):
    vals = {}
    mat = None
    for line in out.splitlines():
        if not line.startswith('addedMass6:'):
            continue
        toks = line.split()[1:]
        if toks[0] == 'matrix':
            mat = [float(t) for t in toks[1:]]
            continue
        i = 0
        while i + 1 < len(toks):
            vals[toks[i]] = toks[i + 1]
            i += 2
    if mat is not None:
        vals['matrix'] = mat
    return vals

def case(**kw):
    body = []
    for k, v in kw.items():
        if isinstance(v, (tuple, list)):
            body.append(f'{k} (' + ' '.join(str(x) for x in v) + ');')
        else:
            body.append(f'{k} {v};')
    return 'addedMass6 { ' + ' '.join(body) + ' }\n'

def lamb_alpha_py(a, b, c, idx):
    ax = [a, b, c]
    s2 = min(a, b, c) ** 2
    n = 8000
    U = 30.0
    h = U / n
    def f(u):
        eu = math.exp(u)
        lam = s2 * (eu - 1.0)
        dl = s2 * eu
        return dl / ((ax[idx] ** 2 + lam) * math.sqrt((a*a+lam)*(b*b+lam)*(c*c+lam)))
    s = f(0.0) + f(U)
    for i in range(1, n):
        s += (4.0 if i % 2 else 2.0) * f(i * h)
    return a * b * c * s * h / 3.0

def py_mass6(rho, axes, off=(0,0,0), rot=(0,0,1,0)):
    a, b, c = axes
    vol = 4.0 / 3.0 * PI * a * b * c
    m0 = rho * vol
    alpha = [lamb_alpha_py(a, b, c, i) for i in range(3)]
    k = [al / (2.0 - al) for al in alpha]
    mp = [m0 * kk for kk in k]
    axx, axy, axz, ang = rot
    nn = math.sqrt(axx*axx + axy*axy + axz*axz)
    ux, uy, uz = axx/nn, axy/nn, axz/nn
    ca, sa = math.cos(ang), math.sin(ang)
    R = [[ca + ux*ux*(1-ca), ux*uy*(1-ca) - uz*sa, ux*uz*(1-ca) + uy*sa],
         [uy*ux*(1-ca) + uz*sa, ca + uy*uy*(1-ca), uy*uz*(1-ca) - ux*sa],
         [uz*ux*(1-ca) - uy*sa, uz*uy*(1-ca) + ux*sa, ca + uz*uz*(1-ca)]]
    M = [[sum(R[i][p] * mp[p] * R[j][p] for p in range(3)) for j in range(3)] for i in range(3)]
    rx, ry, rz = off
    S = [[0, -rz, ry], [rz, 0, -rx], [-ry, rx, 0]]
    MS = [[sum(M[i][p] * S[p][j] for p in range(3)) for j in range(3)] for i in range(3)]
    SM = [[sum(S[i][p] * M[p][j] for p in range(3)) for j in range(3)] for i in range(3)]
    SMS = [[sum(SM[i][p] * S[p][j] for p in range(3)) for j in range(3)] for i in range(3)]
    A6 = [[0.0] * 6 for _ in range(6)]
    for i in range(3):
        for j in range(3):
            A6[i][j] = M[i][j]
            A6[i][j + 3] = -MS[i][j]
            A6[i + 3][j] = SM[i][j]
            A6[i + 3][j + 3] = -SMS[i][j]
    return dict(volume=vol, m0=m0, alpha=alpha, k=k, mp=mp, matrix=A6)

# 1. base ellipsoid rotated and offset
p0 = subprocess.run([EXE, BASE], capture_output=True, text=True)
ok(p0.returncode == 0, 'base rc')
v = parse(p0.stdout)
ref = py_mass6(1000.0, (0.5, 0.3, 0.2), (0.1, -0.05, 0.02), (0.0, 0.0, 1.0, 0.3))
ok(close(float(v['volume']), ref['volume'], 1e-10), 'base volume')
ok(close(float(v['m0']), ref['m0'], 1e-10), 'base m0')
k_tok = v['k']
# parse k/mPrincipal vectors separately (they are multi-token in same line)
line2 = [l for l in p0.stdout.splitlines() if l.startswith('addedMass6: volume')][0].split()
def after(tok):
    i = line2.index(tok)
    return [float(line2[i+1]), float(line2[i+2]), float(line2[i+3])]
kv = after('k'); mpv = after('mPrincipal')
for i in range(3):
    ok(close(kv[i], ref['k'][i], 5e-7), f'base k{i}')
    ok(close(mpv[i], ref['mp'][i], 5e-7), f'base mp{i}')
    ok(0 < kv[i] < 1.5, f'base k{i} physical range')
mat = v['matrix']
ok(len(mat) == 36, 'base matrix length 36')
for i in range(6):
    for j in range(6):
        ok(close(mat[i*6+j], ref['matrix'][i][j], 5e-7, 1e-9), f'base M{i}{j}')
        ok(close(mat[i*6+j], mat[j*6+i], 1e-9, 1e-10), f'base symmetry {i}{j}')
ok(abs(float(v['symmetryError'])) < 1e-9, 'base symmetryError')
tr = sum(mat[i*6+i] for i in range(6))
ok(close(float(v['trace']), tr, 1e-9), 'base trace')
ok(close(float(v['minEigenvalue']), 0.0, 1e-4, 1e-7), 'base min eigenvalue zero (offset axis mode)')
ok(float(v['maxEigenvalue']) > 100.0, 'base max eigenvalue large')
ok(float(v['couplingNorm']) > 0.1 and float(v['rotationalNorm']) > 0.1, 'base coupling/rotational norms nonzero')
# matrix norm matches Frobenius
fn = math.sqrt(sum(x*x for x in mat))
ok(close(float(v['matrixNorm']), fn, 1e-9), 'base matrixNorm')

# 2. sphere: k=1/2 exactly, M=0.5*m0*I, zero coupling and rotational blocks
rc, out, _ = run(case(rho=1000.0, axes=(0.5, 0.5, 0.5)))
ok(rc == 0, 'sphere rc'); vs = parse(out)
line = [l for l in out.splitlines() if l.startswith('addedMass6: volume')][0].split()
def after_line(line, tok):
    i = line.index(tok)
    return [float(line[i+1]), float(line[i+2]), float(line[i+3])]
ks = after_line(line, 'k'); mps = after_line(line, 'mPrincipal')
vol_ex = 4.0 / 3.0 * PI * 0.5 ** 3
m0s = 1000.0 * vol_ex
for i in range(3):
    ok(close(ks[i], 0.5, 2e-7), f'sphere k={i}')
    ok(close(mps[i], 0.5 * m0s, 2e-7), f'sphere m={i}')
ms = vs['matrix']
for i in range(3):
    for j in range(3):
        ok(close(ms[i*6+j], (0.5*m0s if i == j else 0.0), 2e-7, 1e-7), f'sphere M {i}{j}')
        ok(abs(ms[i*6+j+3]) < 1e-7 and abs(ms[(i+3)*6+j]) < 1e-7, f'sphere coupling {i}{j}')
        ok(abs(ms[(i+3)*6+j+3]) < 1e-7, f'sphere rot block {i}{j}')
ok(abs(float(vs['minEigenvalue'])) < 1e-6, 'sphere min eig 0')
ok(close(float(vs['maxEigenvalue']), 0.5*m0s, 2e-7), 'sphere max eig')

# 3. pure 90-deg rotation swaps x/y mass entries
rc, out, _ = run(case(rho=1.0, axes=(1.0, 2.0, 3.0), rotation=(0, 0, 1, PI/2)))
ok(rc == 0, 'rot90 rc'); vr = parse(out); rr = py_mass6(1.0, (1,2,3), (0,0,0), (0,0,1,PI/2))
m90 = vr['matrix']
ok(all(abs(m90[i*6+j]) < 1e-7 for i in range(3) for j in range(3) if i != j), 'rot90 M off-diagonal zero')
ok(all(abs(m90[i*6+j]) < 1e-7 for i in range(6) for j in range(6) if (i < 3) != (j < 3) or (i >= 3 and j >= 3)), 'rot90 coupling/rot blocks zero')
ok(close(m90[0], rr['matrix'][0][0], 5e-7), 'rot90 Mxx')
ok(close(m90[7], rr['matrix'][1][1], 5e-7), 'rot90 Myy')
ok(m90[0] != m90[7], 'rot90 swaps distinct principal masses')
ok(abs(float(vr['rotationalNorm'])) < 1e-9, 'rot90 zero rotational block')

# 4. offset along x: analytic B and C entries
rc, out, _ = run(case(rho=1.0, axes=(0.5, 0.5, 0.5), offset=(0.2, 0.0, 0.0)))
ok(rc == 0, 'offset rc'); vo = parse(out)
mo = vo['matrix']
mp = float(vo['mPrincipal'].split()[0]) if 'mPrincipal' in vo else 0.0
line = [l for l in out.splitlines() if l.startswith('addedMass6: volume')][0].split()
mp = after_line(line, 'mPrincipal')[0]
rx = 0.2
ok(close(mo[0*6+3], 0.0, 1e-9, 1e-10), 'offset B x,rx zero')
ok(close(mo[1*6+5], mp * rx, 5e-7), 'offset B y,rz = +m rx')
ok(close(mo[2*6+4], -mp * rx, 5e-7), 'offset B z,ry = -m rx')
ok(close(mo[4*6+4], mp * rx * rx, 5e-7), 'offset C ry,ry = m rx^2')
ok(close(mo[5*6+5], mp * rx * rx, 5e-7), 'offset C rz,rz = m rx^2')
ok(close(mo[3*6+3], 0.0, 1e-9, 1e-10), 'offset C rx,rx zero')
ok(close(float(vo['minEigenvalue']), 0.0, 1e-6, 1e-8), 'offset min eig zero')
# kinetic energy 0.5 w^T M w positive for nonzero V,Omega
w = [1.0, -0.5, 0.25, 0.3, 0.2, -0.1]
T = 0.5 * sum(w[i] * mo[i*6+j] * w[j] for i in range(6) for j in range(6))
ok(T > 0, 'offset quadratic form positive')

# 5. equivariance under joint rotation of body and offset (z 90 deg)
rc0, o0, _ = run(case(rho=2.0, axes=(1.0, 0.6, 0.3), offset=(0.2, -0.1, 0.05)))
rc1, o1, _ = run(case(rho=2.0, axes=(1.0, 0.6, 0.3), offset=(0.1, 0.2, 0.05), rotation=(0, 0, 1, PI/2)))
v0, v1 = parse(o0), parse(o1)
# rotate reference-frame velocity/angular vectors (x,y)->(y,-x)
def rotw(w):
    return [-w[1], w[0], w[2], -w[4], w[3], w[5]]
for w in ([1,0.2,-0.3,0.1,0.15,0.05], [0,1,0,0,0,1]):
    w1 = rotw(w)
    T0 = sum(w[i] * v0['matrix'][i*6+j] * w[j] for i in range(6) for j in range(6))
    T1 = sum(w1[i] * v1['matrix'][i*6+j] * w1[j] for i in range(6) for j in range(6))
    ok(close(T0, T1, 5e-7), 'joint rotation kinetic-energy equivariance')

# 6. scaling rho and axes
rc, out, _ = run(case(rho=3000.0, axes=(0.5, 0.3, 0.2), offset=(0.1, -0.05, 0.02), rotation=(0, 0, 1, 0.3)))
v_rho = parse(out)
for i in range(36):
    ok(close(v_rho['matrix'][i], mat[i] * 3.0, 5e-7, 1e-7), f'rho scale entry {i}')
rc, out, _ = run(case(rho=1000.0, axes=(1.0, 0.6, 0.4), offset=(0.1, -0.05, 0.02), rotation=(0, 0, 1, 0.3)))
v_ax = parse(out)
for i in range(36):
    ok(close(v_ax['matrix'][i], mat[i] * 8.0, 5e-7, 1e-7), f'axes scale entry {i}')
# spheroid analytic k values
rc, out, _ = run(case(rho=1000.0, axes=(0.5, 0.5, 1.0)))
ok(rc == 0, 'spheroid rc')
line = [l for l in out.splitlines() if l.startswith('addedMass6: volume')][0].split()
ksp = after_line(line, 'k')
e = math.sqrt(1.0 - 0.5**2)
alpha_c = 2.0 * (1 - e*e) / (e**3) * (math.atanh(e) - e)
k_c = alpha_c / (2.0 - alpha_c)
k_r = (1.0 - alpha_c/2.0) / (2.0 - (1.0 - alpha_c/2.0))
ok(close(ksp[0], k_r, 2e-6), f'spheroid transverse k {ksp[0]} vs {k_r}')
ok(close(ksp[2], k_c, 2e-6), f'spheroid axial k {ksp[2]} vs {k_c}')

# 7. refusals
bad = [
    'notMass { rho 1; axes (1 1 1); }\n',
    'addedMass6 { axes (1 1 1); }\n',
    'addedMass6 { rho 1; }\n',
    case(rho=0, axes=(1, 1, 1)),
    case(rho=-1, axes=(1, 1, 1)),
    case(rho=1, axes=(0, 1, 1)),
    case(rho=1, axes=(1, -1, 1)),
    case(rho=1, axes=()),
    'addedMass6 { rho 1; axes (1 1); }\n',
    'addedMass6 { rho 1; axes (1 1 1 1); }\n',
    'addedMass6 { rho 1; axes (1 1 1); offset (1 2); }\n',
    'addedMass6 { rho 1; axes (1 1 1); offset (1 2 3 4); }\n',
    'addedMass6 { rho 1; axes (1 1 1); rotation (0 0 0 1); }\n',
    'addedMass6 { rho 1; axes (1 1 1); rotation (1 2 3); }\n',
    'addedMass6 { rho 1; axes (1 1 1); rotation (1 2 3 4 5); }\n',
    'addedMass6 { rho 1; axes (1 1 1); bogus 2; }\n',
    'addedMass6 { rho 1; axes (1 1 1); offset (1 2 3); bogus 2; }\n',
    case(rho=1, axes=(1, 1, 1), rotation=(0, 0, 0, 1)),
]
for i, txt in enumerate(bad):
    rc, out, err = run(txt)
    ok(rc != 0, f'refusal {i} returned 0')
    ok('addedMass6' in (out + err), f'refusal {i} message lacks addedMass6')
    if rc != 0:
        refusals += 1

print(f'MASS6 checks={checks} failures={len(fails)} refusals={refusals}')
for m in fails[:30]:
    print('FAIL:', m)
sys.exit(1 if fails else 0)
