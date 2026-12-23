#!/usr/bin/env python3
"""5.603 PREOS independent pure-stdlib checker for chflow-3d-pr-eos."""
import math, subprocess, sys, tempfile, os

EXE, BASE = sys.argv[1], sys.argv[2]
R = 8.314462618
checks = refusals = 0
fails = []

def ok(cond, msg):
    global checks
    checks += 1
    if not cond:
        fails.append(msg)

def close(a, b, rel=2e-9, abs_=1e-10):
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
    for line in out.splitlines():
        if line.startswith('prEos:'):
            toks = line.split()[1:]
            i = 0
            while i + 1 < len(toks):
                vals[toks[i]] = toks[i+1]
                i += 2
    return vals

def case(**kw):
    body = ' '.join(f'{k} {v};' for k, v in kw.items())
    return f'prEos {{ {body} }}\n'

def py_pr(Tc, Pc, omega, T, p, phase='gas'):
    kappa = 0.37464 + 1.54226 * omega - 0.26992 * omega * omega
    m = 1.0 + kappa * (1.0 - math.sqrt(T / Tc))
    ac = 0.45724 * R * R * Tc * Tc / Pc
    b = 0.07780 * R * Tc / Pc
    a = ac * m * m
    da = ac * (-m * kappa / math.sqrt(T * Tc))
    A = a * p / (R * R * T * T)
    B = b * p / (R * T)
    c2 = -(1.0 - B)
    c1 = A - 3 * B * B - 2 * B
    c0 = -(A * B - B * B - B ** 3)
    f = lambda z: ((z + c2) * z + c1) * z + c0
    # independent scan+bisection roots on (B, 10)
    lo = B + 1e-12
    hi = max(10.0, 4.0 * B + 2.0)
    n = 20000
    roots = []
    x0 = lo
    y0 = f(x0)
    for i in range(1, n + 1):
        x1 = lo + (hi - lo) * i / n
        y1 = f(x1)
        if y0 == 0.0:
            roots.append(x0)
        elif y0 * y1 < 0:
            a_, b_ = x0, x1
            ya = y0
            for _ in range(80):
                mid = 0.5 * (a_ + b_)
                ym = f(mid)
                if ya * ym <= 0:
                    b_ = mid
                else:
                    a_, ya = mid, ym
            roots.append(0.5 * (a_ + b_))
        x0, y0 = x1, y1
    roots.sort()
    Z = roots[-1] if phase == 'gas' else roots[0]
    v = Z * R * T / p
    pchk = R * T / (v - b) - a / (v * (v + b) + b * (v - b))
    sq2 = math.sqrt(2.0)
    lt = math.log((Z + (1 + sq2) * B) / (Z + (1 - sq2) * B))
    Hres = R * T * (Z - 1) + (T * da - a) / (2 * sq2 * b) * lt
    Sres = R * math.log(Z - B) + da / (2 * sq2 * b) * lt
    lnPhi = Z - 1 - math.log(Z - B) - A / (2 * sq2 * B) * lt
    return dict(a=a, b=b, dAdT=da, A=A, B=B, Z=Z, v=v, pCheck=pchk,
                Hres=Hres, Sres=Sres, lnPhi=lnPhi, roots=roots)

# 1. base case (methane 300 K 1 bar gas)
p = subprocess.run([EXE, BASE], capture_output=True, text=True)
ok(p.returncode == 0, 'base returncode')
v = parse(p.stdout)
Tc, Pc, om, T, p0 = 190.564, 4.5992e6, 0.01142, 300.0, 1.0e5
ref = py_pr(Tc, Pc, om, T, p0)
for k in ['a', 'b', 'dAdT', 'A', 'B', 'Z', 'v', 'pCheck', 'Hres', 'Sres', 'lnPhi']:
    ok(close(float(v[k]), ref[k], 3e-9, 1e-11), f'base {k} got {v[k]} ref {ref[k]}')
ok(abs(float(v['relPError'])) < 1e-11, 'base pressure residual')
ok(abs(float(v['zResidual'])) < 1e-11, 'base cubic residual')
ok(0 < float(v['B']) < float(v['Z']) < 1.0, 'base Z in (B,1)')
ok(close(float(v['R']), R, 1e-12), 'base R constant')
ok(v.get('phase') == 'gas', 'base phase')
ok(float(v['Hres']) < 0 and float(v['Sres']) < 0 and float(v['lnPhi']) < 0, 'base departure signs')

# 2. critical point: universal PR Zc = 0.3074013...
for om in [0.0, 0.25, 0.7]:
    rc, out, err = run(case(Tc=100.0, Pc=1.0e6, omega=om, T=100.0, p=1.0e6))
    ok(rc == 0, f'critical rc om={om}')
    vv = parse(out)
    rr = py_pr(100.0, 1.0e6, om, 100.0, 1.0e6)
    ok(close(float(vv['Z']), rr['Z'], 2e-7, 1e-8), f'critical Z om={om} got {vv["Z"]} ref {rr["Z"]}')
    ok(close(float(vv['Z']), 0.321379025174, 2e-7), f'critical near-triple root om={om}')
    ok(abs(float(vv['zResidual'])) < 1e-10, f'critical cubic residual om={om}')
    ok(0 < float(vv['B']) < float(vv['Z']), f'critical Z>B om={om}')

# 3. low-pressure ideal-gas limit
rc, out, err = run(case(Tc=190.564, Pc=4.5992e6, omega=0.01142, T=300.0, p=1.0))
ok(rc == 0, 'low-p rc'); vv = parse(out)
ok(abs(float(vv['Z']) - 1.0) < 2e-7, 'low-p Z->1')
ok(abs(float(vv['Hres'])) < 2e-3, 'low-p Hres->0')
ok(abs(float(vv['Sres'])) < 2e-5, 'low-p Sres->0')
ok(abs(float(vv['lnPhi'])) < 2e-7, 'low-p lnPhi->0')

# 4. three-root region: gas and liquid roots differ, both converge
rcg, outg, _ = run(case(Tc=190.564, Pc=4.5992e6, omega=0.01142, T=150.0, p=1.0e6, phase='gas'))
rcl, outl, _ = run(case(Tc=190.564, Pc=4.5992e6, omega=0.01142, T=150.0, p=1.0e6, phase='liquid'))
ok(rcg == 0 and rcl == 0, 'two-phase roots rc')
vg, vl = parse(outg), parse(outl)
ok(len(ref := py_pr(190.564, 4.5992e6, 0.01142, 150.0, 1.0e6).get('roots', [])) >= 3, 'python sees 3 roots')
ok(float(vg['Z']) > float(vl['Z']), 'gas root > liquid root')
for vv, ph in [(vg, 'gas'), (vl, 'liquid')]:
    rr = py_pr(190.564, 4.5992e6, 0.01142, 150.0, 1.0e6, ph)
    for k in ['a', 'b', 'A', 'B', 'Z', 'v', 'Hres', 'Sres', 'lnPhi']:
        ok(close(float(vv[k]), rr[k], 5e-8, 1e-10), f'150K {ph} {k} got {vv[k]} ref {rr[k]}')
    ok(abs(float(vv['relPError'])) < 1e-10, f'150K {ph} pressure residual')
    ok(abs(float(vv['zResidual'])) < 1e-10, f'150K {ph} cubic residual')
ok(float(vl['Hres']) < float(vg['Hres']), 'liquid Hres more negative')
ok(close(float(vl['v']), R * 150.0 * float(vl['Z']) / 1.0e6, 1e-9), 'liquid molar volume')
# liquid more dense and its Z is smallest root
ok(float(vl['Z']) < 0.1 and float(vg['Z']) > 0.5, 'root separation')

# 5. temperature sweep at 3 MPa: independent values + monotone Z toward 1
prevZ = -1.0
for TT in [250.0, 300.0, 400.0, 500.0]:
    rc, out, _ = run(case(Tc=190.564, Pc=4.5992e6, omega=0.01142, T=TT, p=3.0e6))
    ok(rc == 0, f'sweep rc {TT}')
    vv = parse(out); rr = py_pr(190.564, 4.5992e6, 0.01142, TT, 3.0e6)
    for k in ['Z', 'Hres', 'Sres', 'lnPhi', 'pCheck']:
        ok(close(float(vv[k]), rr[k], 5e-8, 1e-10), f'sweep {TT} {k}')
    Z = float(vv['Z'])
    ok(Z > prevZ, f'Z increases with T {TT}')
    prevZ = Z

# 6. scaling: Pc x2 halves a,b; p x10 moves Z toward 1 at high T
rc0, o0, _ = run(case(Tc=190.564, Pc=4.5992e6, omega=0.01142, T=500.0, p=1.0e5))
rc1, o1, _ = run(case(Tc=190.564, Pc=9.1984e6, omega=0.01142, T=500.0, p=1.0e5))
v0, v1 = parse(o0), parse(o1)
ok(close(float(v0['a']), 2 * float(v1['a']), 1e-9), 'Pc doubles a halves')
ok(close(float(v0['b']), 2 * float(v1['b']), 1e-9), 'Pc doubles b halves')
ok(abs(float(v1['Z']) - 1.0) < abs(float(v0['Z']) - 1.0), 'higher Pc closer to ideal at high T')
# omega=0 removes kappa slope at Tr=1
rc, out, _ = run(case(Tc=200.0, Pc=5e6, omega=0.0, T=200.0, p=5e6))
vv = parse(out)
ok(close(float(vv['dAdT']), -0.37464 * 0.45724 * R * R * 200.0 / 5e6, 1e-9), 'omega=0 dAdT')
ok(abs(float(vv['A']) - float(vv['B']) * 0.45724 / 0.07780) < 1e-9, 'A/B ratio at Tc')

# 7. refusals
bad = [
    'prEos { Tc 1; }',  # missing everything
    case(Pc=1e6, omega=0.1, T=300, p=1e5),
    case(Tc=190, omega=0.1, T=300, p=1e5),
    case(Tc=190, Pc=1e6, T=300, p=1e5),
    case(Tc=190, Pc=1e6, omega=0.1, p=1e5),
    case(Tc=190, Pc=1e6, omega=0.1, T=300),
    case(Tc=0, Pc=1e6, omega=0.1, T=300, p=1e5),
    case(Tc=-190, Pc=1e6, omega=0.1, T=300, p=1e5),
    case(Tc=190, Pc=0, omega=0.1, T=300, p=1e5),
    case(Tc=190, Pc=1e6, omega=0.1, T=0, p=1e5),
    case(Tc=190, Pc=1e6, omega=0.1, T=300, p=-1),
    case(Tc=190, Pc=1e6, omega=-1.1, T=300, p=1e5),
    case(Tc=190, Pc=1e6, omega=1.1, T=300, p=1e5),
    case(Tc=190, Pc=1e6, omega=0.1, T=300, p=1e5, phase='solid'),
    case(Tc=190, Pc=1e6, omega=0.1, T=300, p=1e5, bogus=3),
    'notprEos { Tc 190; Pc 1e6; omega 0.1; T 300; p 1e5; }\n',
    'prEos { Tc 190; Pc 1e6; omega 0.1; T 300; }\n',
    '',
]
for i, txt in enumerate(bad):
    rc, out, err = run(txt)
    ok(rc != 0, f'refusal {i} returned 0')
    ok('prEos' in (out + err), f'refusal {i} message lacks prEos')
    if rc != 0:
        refusals += 1

print(f'PREOS checks={checks} failures={len(fails)} refusals={refusals}')
for m in fails[:30]:
    print('FAIL:', m)
sys.exit(1 if fails else 0)
