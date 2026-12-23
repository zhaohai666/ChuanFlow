#!/usr/bin/env python3
"""5.604 MOVINGMONO independent pure-stdlib checker for chflow-3d-moving-source."""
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

def close(a, b, rel=2e-8, abs_=1e-11):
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
        if line.startswith('movingSource:'):
            toks = line.split()[1:]
            i = 0
            while i + 1 < len(toks):
                vals[toks[i]] = toks[i + 1]
                i += 2
    return vals

def case(**kw):
    body = []
    for k, v in kw.items():
        if k == 'observer':
            body.append(f'observer ({v[0]} {v[1]} {v[2]});')
        else:
            body.append(f'{k} {v};')
    return 'movingSource { ' + ' '.join(body) + ' }\n'

def py_solve(rho, c, freq, amp, motion, speed, radius, obs, t):
    def st(tau):
        if motion == 'static':
            return (0.0, 0.0, 0.0), (0.0, 0.0, 0.0), (0.0, 0.0, 0.0)
        if motion == 'linear':
            return (speed * tau, 0.0, 0.0), (speed, 0.0, 0.0), (0.0, 0.0, 0.0)
        om = speed / radius
        th = om * tau
        x = (radius * math.cos(th), radius * math.sin(th), 0.0)
        v = (-speed * math.sin(th), speed * math.cos(th), 0.0)
        a = (-om * om * x[0], -om * om * x[1], 0.0)
        return x, v, a
    def Rof(tau):
        x, _, _ = st(tau)
        return math.sqrt(sum((obs[i] - x[i]) ** 2 for i in range(3)))
    lo = t - (math.sqrt(sum(o * o for o in obs)) + radius + speed * abs(t) + 10.0) / c - 10.0
    hi = t
    # g(t)=te+R/c-t is monotone increasing when speed<c
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if mid + Rof(mid) / c - t < 0:
            lo = mid
        else:
            hi = mid
    te = 0.5 * (lo + hi)
    x, v, a = st(te)
    dx = [obs[i] - x[i] for i in range(3)]
    R = math.sqrt(sum(d * d for d in dx))
    n = [d / R for d in dx]
    Mr = sum(v[i] * n[i] for i in range(3)) / c
    M2 = sum(q * q for q in v) / (c * c)
    Mr2 = Mr * Mr
    # time derivative of n: dn/dt = -(v - (v.n)n)/R
    vn = sum(v[i] * n[i] for i in range(3))
    dn = [-(v[i] - vn * n[i]) / R for i in range(3)]
    Mdot = (sum(a[i] * n[i] for i in range(3)) + sum(v[i] * dn[i] for i in range(3))) / c
    om = 2 * PI * freq
    Q = amp * math.sin(om * te)
    dQ = amp * om * math.cos(om * te)
    d = 1 - Mr
    p = rho / (4 * PI) * (dQ / (R * d * d) + Q * (c * Mr / (R * R * d * d) + Mdot / (R * d ** 3)))
    return dict(te=te, R=R, Mr=Mr, Mdot=Mdot, Q=Q, dQ=dQ, doppler=1 / d, p=p,
                residual=te + R / c - t)

# 1. base circular case
p0 = subprocess.run([EXE, BASE], capture_output=True, text=True)
ok(p0.returncode == 0, 'base rc')
v = parse(p0.stdout)
ref = py_solve(1.2, 340.0, 100.0, 0.01, 'circular', 50.0, 1.0, (5.0, 0.0, 0.0), 0.03)
for k in ['te', 'R', 'Mr', 'MdotR', 'Q', 'dQdt', 'doppler', 'p']:
    key = {'MdotR': 'Mdot', 'dQdt': 'dQ'}.get(k, k)
    ok(close(float(v[k]), ref[key], 3e-8, 1e-11), f'base {k} got {v[k]} ref {ref[key]}')
ok(abs(float(v['retardedResidual'])) < 1e-14, 'base retarded residual')
ok(abs(float(v['newtonResidual'])) < 1e-14, 'base newton residual')
ok(abs(float(v['te']) + float(v['R']) / 340.0 - 0.03) < 1e-13, 'base retarded identity')
ok(float(v['Mr']) < 0 and float(v['doppler']) < 1, 'base receding segment Doppler')
ok(abs(float(v['p'])) > 1e-4, 'base pressure nonzero')

# 2. static source: exact p = rho/(4piR) amp*omega*cos(omega*(t-R/c))
for obs, t in [((3.0, 0.0, 0.0), 0.01), ((0.0, 4.0, 0.0), 0.02)]:
    rc, out, _ = run(case(rho=1.2, c=340.0, frequency=50.0, amplitude=0.02, motion='static',
                          speed=0.0, observer=obs, t=t))
    ok(rc == 0, f'static rc {obs}')
    vv = parse(out)
    R = math.sqrt(sum(o * o for o in obs))
    te = t - R / 340.0
    pex = 1.2 / (4 * PI * R) * 0.02 * (2 * PI * 50.0) * math.cos(2 * PI * 50.0 * te)
    ok(close(float(vv['te']), te, 1e-12), f'static te {obs}')
    ok(abs(float(vv['Mr'])) < 1e-14 and abs(float(vv['MdotR'])) < 1e-14, f'static M=0 {obs}')
    ok(close(float(vv['p']), pex, 1e-9), f'static p analytic {obs}')
    ok(close(float(vv['Q']), 0.02 * math.sin(2 * PI * 50.0 * te), 1e-9), f'static Q {obs}')

# 3. constant-velocity linear motion: analytic retarded time, approaching/receding Doppler
c, rho, freq, amp, speed, t = 340.0, 1.2, 100.0, 0.01, 85.0, 0.02
D = 10.0
for label, obs, sign in [('approach', (D, 0.0, 0.0), -1.0), ('recede', (-D, 0.0, 0.0), 1.0)]:
    rc, out, _ = run(case(rho=rho, c=c, frequency=freq, amplitude=amp, motion='linear',
                          speed=speed, observer=obs, t=t))
    ok(rc == 0, f'linear {label} rc'); vv = parse(out)
    beta = speed / c
    te_an = (t - D / c) / (1.0 + sign * beta)  # approach: R=D-v te => (1-beta)
    R_an = D + sign * speed * te_an
    Mr_an = -sign * beta
    ok(close(float(vv['te']), te_an, 2e-9), f'linear {label} te analytic')
    ok(close(float(vv['R']), R_an, 2e-9), f'linear {label} R analytic')
    ok(close(float(vv['Mr']), Mr_an, 2e-9), f'linear {label} Mr analytic')
    ok(close(float(vv['doppler']), 1.0 / (1.0 - Mr_an), 2e-9), f'linear {label} doppler')
    ok(abs(float(vv['MdotR'])) < 1e-12, f'linear {label} Mdot=0')
    te = te_an
    om = 2 * PI * freq
    Q = amp * math.sin(om * te); dQ = amp * om * math.cos(om * te)
    d = 1 - Mr_an
    pex = rho / (4 * PI) * (dQ / (R_an * d * d) + Q * c * Mr_an / (R_an * R_an * d * d))
    ok(close(float(vv['p']), pex, 1e-9), f'linear {label} p analytic')
    ok(abs(float(vv['retardedResidual'])) < 1e-14, f'linear {label} residual')
# approaching Doppler magnifies p relative to static solution at same t? check doppler >1
rc_a, oa, _ = run(case(rho=rho, c=c, frequency=freq, amplitude=amp, motion='linear', speed=speed, observer=(D, 0.0, 0.0), t=t))
rc_r, o_r, _ = run(case(rho=rho, c=c, frequency=freq, amplitude=amp, motion='linear', speed=speed, observer=(-D, 0.0, 0.0), t=t))
va, vr_ = parse(oa), parse(o_r)
ok(float(va['doppler']) > 1.0 and float(vr_['doppler']) < 1.0, 'linear Doppler factors straddle 1')
ok(abs(float(va['p'])) > abs(float(vr_['p'])), 'approaching amplitude larger than receding')

# 4. circular with observer on z axis: R constant, Mr=0, exact static-like harmonic
rc, out, _ = run(case(rho=1.2, c=340.0, frequency=100.0, amplitude=0.01, motion='circular',
                      speed=50.0, radius=1.0, observer=(0.0, 0.0, 5.0), t=0.03))
ok(rc == 0, 'circular z-axis rc'); vv = parse(out)
Rz = math.sqrt(25.0 + 1.0); te = 0.03 - Rz / 340.0
pz = 1.2 / (4 * PI * Rz) * 0.01 * (2 * PI * 100.0) * math.cos(2 * PI * 100.0 * te)
ok(close(float(vv['R']), Rz, 1e-12), 'z-axis R constant')
ok(abs(float(vv['Mr'])) < 1e-13 and abs(float(vv['MdotR'])) < 1e-13, 'z-axis zero Doppler/Mdot')
ok(close(float(vv['p']), pz, 1e-9), 'z-axis p analytic')
ok(abs(float(vv['p'])) > 0, 'z-axis p nonzero')

# 5. circular acceleration term matters and Mdot formula verified
v0 = parse(subprocess.run([EXE, BASE], capture_output=True, text=True).stdout)
# recompute without Mdot term from separated outputs
om = 2 * PI * 100.0
Q, dQ = float(v0['Q']), float(v0['dQdt'])
R, Mr, Mdot = float(v0['R']), float(v0['Mr']), float(v0['MdotR'])
d = 1 - Mr
p_nomdot = 1.2 / (4 * PI) * (dQ / (R * d * d) + Q * (340.0 * Mr / (R * R * d * d)))
ok(abs(float(v0['p']) - p_nomdot) > 1e-4, 'circular Mdot contribution significant')
ok(close(Mdot, -4.27695230032, 1e-8), 'circular Mdot value')

# 6. linearity in amplitude and rho; observer mirror symmetry; circular left-right?
for scale_k, mult in [('amplitude', 2.5), ('rho', 0.4)]:
    kw = dict(rho=1.2, c=340.0, frequency=100.0, amplitude=0.01, motion='circular',
              speed=50.0, radius=1.0, observer=(5.0, 0.0, 0.0), t=0.03)
    kw[scale_k] = kw[scale_k] * mult
    rc, out, _ = run(case(**kw)); vv = parse(out)
    ok(rc == 0 and close(float(vv['p']), float(v0['p']) * mult, 2e-8), f'linearity {scale_k}')
# mirror observer (5 -> -5) gives same |p| because circular path symmetry at te? check via independent
rc, out, _ = run(case(rho=1.2, c=340.0, frequency=100.0, amplitude=0.01, motion='circular', speed=50.0, radius=1.0, observer=(-5.0, 0.0, 0.0), t=0.03))
vv = parse(out); rr = py_solve(1.2, 340.0, 100.0, 0.01, 'circular', 50.0, 1.0, (-5.0, 0.0, 0.0), 0.03)
ok(close(float(vv['p']), rr['p'], 2e-8), 'mirror observer independent')
# frequency doubled scales dQ term and phase
rc, out, _ = run(case(rho=1.2, c=340.0, frequency=200.0, amplitude=0.01, motion='static', speed=0.0, observer=(5.0, 0.0, 0.0), t=0.03))
vv = parse(out); te = 0.03 - 5.0 / 340.0
pex = 1.2 / (4 * PI * 5.0) * 0.01 * 2 * PI * 200.0 * math.cos(2 * PI * 200.0 * te)
ok(close(float(vv['p']), pex, 1e-9), 'frequency scaling static')

# 7. refusals
bad = [
    'notMoving { rho 1.2; c 340; frequency 100; amplitude 0.01; motion static; speed 0; observer (1 0 0); t 0.01; }\n',
    'movingSource { c 340; frequency 100; amplitude 0.01; motion static; speed 0; observer (1 0 0); t 0.01; }\n',
    case(rho=1.2, frequency=100, amplitude=0.01, motion='static', speed=0, observer=(1, 0, 0), t=0.01),
    case(rho=1.2, c=340, amplitude=0.01, motion='static', speed=0, observer=(1, 0, 0), t=0.01),
    case(rho=1.2, c=340, frequency=100, motion='static', speed=0, observer=(1, 0, 0), t=0.01),
    case(rho=1.2, c=340, frequency=100, amplitude=0.01, motion='static', speed=0, observer=(1, 0, 0)),
    case(rho=1.2, c=340, frequency=100, amplitude=0.01, motion='static', speed=0, t=0.01),
    'movingSource { rho 1.2; c 340; frequency 100; amplitude 0.01; motion static; speed 0; observer (1 0); t 0.01; }\n',
    case(rho=-1.2, c=340, frequency=100, amplitude=0.01, motion='static', speed=0, observer=(1, 0, 0), t=0.01),
    case(rho=1.2, c=0, frequency=100, amplitude=0.01, motion='static', speed=0, observer=(1, 0, 0), t=0.01),
    case(rho=1.2, c=340, frequency=0, amplitude=0.01, motion='static', speed=0, observer=(1, 0, 0), t=0.01),
    case(rho=1.2, c=340, frequency=100, amplitude=-0.01, motion='static', speed=0, observer=(1, 0, 0), t=0.01),
    case(rho=1.2, c=340, frequency=100, amplitude=0.01, motion='linear', speed=-5, observer=(1, 0, 0), t=0.01),
    case(rho=1.2, c=340, frequency=100, amplitude=0.01, motion='linear', speed=0, observer=(1, 0, 0), t=0.01),
    case(rho=1.2, c=340, frequency=100, amplitude=0.01, motion='static', speed=5, observer=(1, 0, 0), t=0.01),
    case(rho=1.2, c=340, frequency=100, amplitude=0.01, motion='linear', speed=340, observer=(1, 0, 0), t=0.01),
    case(rho=1.2, c=340, frequency=100, amplitude=0.01, motion='linear', speed=500, observer=(1, 0, 0), t=0.01),
    case(rho=1.2, c=340, frequency=100, amplitude=0.01, motion='circular', speed=50, observer=(5, 0, 0), t=0.01),
    case(rho=1.2, c=340, frequency=100, amplitude=0.01, motion='circular', speed=50, radius=0, observer=(5, 0, 0), t=0.01),
    case(rho=1.2, c=340, frequency=100, amplitude=0.01, motion='circular', speed=50, radius=-1, observer=(5, 0, 0), t=0.01),
    case(rho=1.2, c=340, frequency=100, amplitude=0.01, motion='spiral', speed=10, radius=1, observer=(5, 0, 0), t=0.01),
    case(rho=1.2, c=340, frequency=100, amplitude=0.01, motion='static', speed=0, observer=(0, 0, 0), t=0.01),
    case(rho=1.2, c=340, frequency=100, amplitude=0.01, motion='static', speed=0, observer=(1, 0, 0), t=0.01, bogus=2),
]
for i, txt in enumerate(bad):
    rc, out, err = run(txt)
    ok(rc != 0, f'refusal {i} returned 0')
    ok('movingSource' in (out + err), f'refusal {i} message lacks movingSource')
    if rc != 0:
        refusals += 1

print(f'MOVINGMONO checks={checks} failures={len(fails)} refusals={refusals}')
for m in fails[:30]:
    print('FAIL:', m)
sys.exit(1 if fails else 0)
