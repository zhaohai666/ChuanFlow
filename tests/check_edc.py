#!/usr/bin/env python3
"""5.606 EDC independent pure-stdlib checker for chflow-3d-edc."""
import math, subprocess, sys, tempfile, os

EXE, BASE = sys.argv[1], sys.argv[2]
CXI, CTAU = 2.1377, 0.4082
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
        if line.startswith('edc:'):
            toks = line.split()[1:]
            i = 0
            while i + 1 < len(toks):
                vals[toks[i]] = toks[i + 1]
                i += 2
    return vals

def case(**kw):
    return 'edc { ' + ' '.join(f'{k} {v};' for k, v in kw.items()) + ' }\n'

BASE_KW = dict(rho=1.0, mu=2.0e-5, k=0.5, epsilon=1.0, preExponential=1e7,
               activationTemperature=12000.0, heatRelease=4e7, cp=1200.0,
               YfIn=0.05, YoIn=0.05, Tin=1000.0, Yf0=0.02, Yo0=0.04, T0=900.0,
               stoich=1.0, dt=2e-6, steps=50000)

def py_edc(kw):
    rho, mu, kt, eps = kw['rho'], kw['mu'], kw['k'], kw['epsilon']
    nu = mu / rho
    tau = CTAU * math.sqrt(nu / eps)
    gs = CXI * (nu * eps / (kt * kt)) ** 0.25
    gf = gs / (1 + gs)
    mix = 1.0 / tau
    A, Ea = kw['preExponential'], kw['activationTemperature']
    Q, cp = kw['heatRelease'], kw['cp']
    s = kw.get('stoich', 1.0)
    Yf, Yo, T = kw['Yf0'], kw['Yo0'], kw['T0']
    dt, steps = kw['dt'], kw['steps']
    def rhs(yf, yo, t):
        w = A * math.exp(-Ea / t) * yf * yo
        return (-w + mix * (kw['YfIn'] - yf),
                -s * w + mix * (kw['YoIn'] - yo),
                Q / cp * w + mix * (kw['Tin'] - t))
    maxW, maxT = 0.0, T
    for _ in range(steps):
        a1, b1, c1 = rhs(Yf, Yo, T)
        a2, b2, c2 = rhs(Yf + 0.5*dt*a1, Yo + 0.5*dt*b1, T + 0.5*dt*c1)
        a3, b3, c3 = rhs(Yf + 0.5*dt*a2, Yo + 0.5*dt*b2, T + 0.5*dt*c2)
        a4, b4, c4 = rhs(Yf + dt*a3, Yo + dt*b3, T + dt*c3)
        wMid = A * math.exp(-Ea / (T + 0.5*dt*c1)) * (Yf + 0.5*dt*a1) * (Yo + 0.5*dt*b1)
        maxW = max(maxW, wMid)
        Yf += dt/6 * (a1 + 2*a2 + 2*a3 + a4)
        Yo += dt/6 * (b1 + 2*b2 + 2*b3 + b4)
        T += dt/6 * (c1 + 2*c2 + 2*c3 + c4)
        maxT = max(maxT, T)
    return dict(nu=nu, tauStar=tau, gammaStar=gs, gammaFine=gf, mixRate=mix,
                Yf=Yf, Yo=Yo, T=T, maxReactionRate=maxW, maxT=maxT, tEnd=dt*steps)

# 1. base
p0 = subprocess.run([EXE, BASE], capture_output=True, text=True)
ok(p0.returncode == 0, 'base rc')
v = parse(p0.stdout)
ref = py_edc(BASE_KW)
for k in ['nu', 'tauStar', 'gammaStar', 'gammaFine', 'mixRate', 'Yf', 'Yo', 'T', 'maxReactionRate', 'maxT', 'tEnd']:
    ok(close(float(v[k]), ref[k], 2e-8, 1e-12), f'base {k} got {v[k]} ref {ref[k]}')
ok(close(float(v['Cxi']), CXI, 1e-15) and close(float(v['Ctau']), CTAU, 1e-15), 'base constants')
ok(0 <= float(v['Yf']) <= 1 and 0 <= float(v['Yo']) <= 1, 'base mass fractions in [0,1]')
ok(float(v['T']) > 0 and float(v['maxT']) >= float(v['T']) >= float(v['T0']), 'base temperature growth')
ok(float(v['maxReactionRate']) > 0, 'base reaction rate positive')
ok(float(v['tauStar']) > 0 and 0 < float(v['gammaStar']) < 1 and 0 < float(v['gammaFine']) < 1, 'base EDC fractions')
ok(close(float(v['gammaFine']), float(v['gammaStar']) / (1 + float(v['gammaStar'])), 1e-12), 'base gamma relation')

# 2. EDC scale laws
base_rho, base_k, base_eps, base_mu = BASE_KW['rho'], BASE_KW['k'], BASE_KW['epsilon'], BASE_KW['mu']

def geom(mult, key):
    rows = []
    # only run 1 step to inspect geometric scales cheaply
    kw = dict(BASE_KW); kw['steps'] = 1; kw[key] *= mult
    rc, out, _ = run(case(**kw)); rows.append(parse(out))
    return rows[0]

v_k = geom(4.0, 'k')
ok(close(float(v_k['gammaStar']), float(v['gammaStar']) / 2.0, 1e-9), 'k x4 halves gammaStar')
ok(close(float(v_k['tauStar']), float(v['tauStar']), 1e-12), 'k does not change tauStar')
v_e = geom(16.0, 'epsilon')
ok(close(float(v_e['tauStar']), float(v['tauStar']) / 4.0, 1e-9), 'epsilon x16 quarters tauStar')
ok(close(float(v_e['gammaStar']), float(v['gammaStar']) * 2.0, 1e-9), 'epsilon x16 doubles gammaStar')
v_r = geom(4.0, 'rho')
ok(close(float(v_r['tauStar']), float(v['tauStar']) / 2.0, 1e-9), 'rho x4 halves tauStar')
ok(close(float(v_r['gammaStar']), float(v['gammaStar']) / math.sqrt(2.0), 1e-9), 'rho x4 gammaStar/sqrt2')
v_m = geom(4.0, 'mu')
ok(close(float(v_m['tauStar']), float(v['tauStar']) * 2.0, 1e-9), 'mu x4 doubles tauStar')
ok(close(float(v_m['gammaStar']), float(v['gammaStar']) * math.sqrt(2.0), 1e-9), 'mu x4 gammaStar*sqrt2')
ok(close(float(v_e['mixRate']), 4.0 * float(v['mixRate']), 1e-8), 'eps x16 mixRate x4')

# 3. mixing-only relaxation analytic (reaction suppressed)
kw = dict(BASE_KW)
kw.update(preExponential=1e-12, YfIn=0.05, YoIn=0.02, Yf0=0.01, Yo0=0.03,
          Tin=1000.0, T0=1000.0, dt=1e-6, steps=10000)
rc, out, _ = run(case(**kw)); ok(rc == 0, 'mixing rc')
vm = parse(out); refm = py_edc(kw)
ok(close(float(vm['Yf']), refm['Yf'], 1e-7), 'mixing Yf independent')
ok(close(float(vm['Yo']), refm['Yo'], 1e-7), 'mixing Yo independent')
tau = float(vm['tauStar']); tend = float(vm['tEnd'])
for name, y0, yin in [('Yf', 0.01, 0.05), ('Yo', 0.03, 0.02)]:
    ana = yin + (y0 - yin) * math.exp(-tend / tau)
    ok(close(float(vm[name]), ana, 2e-5), f'mixing {name} analytic')
ok(abs(float(vm['T']) - 1000.0) < 1e-4, 'mixing T stays near reservoir at tiny A')

# 4. stoichiometric invariant Yo - s*Yf = 0 when inflow/initial satisfy it
kw = dict(BASE_KW)
kw.update(stoich=2.0, YfIn=0.05, YoIn=0.10, Yf0=0.02, Yo0=0.04)
rc, out, _ = run(case(**kw)); ok(rc == 0, 'stoich rc')
vs = parse(out)
ok(abs(float(vs['Yo']) - 2.0 * float(vs['Yf'])) < 1e-11, 'stoich invariant')
ok(close(float(vs['Yo']), 2.0 * float(vs['Yf']), 1e-10), 'stoich Yo=2Yf')

# 5. time-step convergence: dt halved, steps doubled
kw = dict(BASE_KW); kw['dt'] = 1e-6; kw['steps'] = 100000
rc, out, _ = run(case(**kw)); ok(rc == 0, 'dt-half rc')
vh = parse(out)
ok(close(float(vh['Yf']), float(v['Yf']), 1e-6), 'dt half Yf')
ok(close(float(vh['Yo']), float(v['Yo']), 1e-6), 'dt half Yo')
ok(close(float(vh['T']), float(v['T']), 1e-6), 'dt half T')
ok(close(float(vh['tEnd']), float(v['tEnd']), 1e-12), 'dt half same end time')
# short-step independent Python matches
kw = dict(BASE_KW); kw['steps'] = 500; kw['dt'] = 2e-6
rc, out, _ = run(case(**kw)); vv = parse(out); rr = py_edc(kw)
for k in ['Yf', 'Yo', 'T', 'maxReactionRate', 'maxT']:
    ok(close(float(vv[k]), rr[k], 1e-9, 1e-13), f'short {k}')

# 6. response monotonicity: higher A raises final T; larger epsilon lowers T (more mixing toward Tin? Tin>T0)
kw = dict(BASE_KW); kw['preExponential'] = 4e7
rc, out, _ = run(case(**kw)); va = parse(out)
ok(float(va['T']) > float(v['T']), 'higher A raises final T')
kw = dict(BASE_KW); kw['Tin'] = 1300.0
rc, out, _ = run(case(**kw)); vt = parse(out)
ok(float(vt['T']) > float(v['T']), 'higher Tin raises final T')
# zero heat release? Q must >0; tiny Q keeps T near Tin
kw = dict(BASE_KW); kw['heatRelease'] = 1.0
rc, out, _ = run(case(**kw)); vq = parse(out)
ok(abs(float(vq['T']) - 1000.0) < 1.0, 'tiny Q relaxes to Tin')

# 7. refusals
base_body = BASE_KW.copy()
bad = [
    'notEdc { rho 1; }\n',
    'edc { rho 1; }\n',
    case(**{**base_body, 'rho': 0}),
    case(**{**base_body, 'mu': 0}),
    case(**{**base_body, 'k': -0.5}),
    case(**{**base_body, 'epsilon': 0}),
    case(**{**base_body, 'preExponential': -1}),
    case(**{**base_body, 'activationTemperature': 0}),
    case(**{**base_body, 'heatRelease': 0}),
    case(**{**base_body, 'cp': -1}),
    case(**{**base_body, 'YfIn': 1.2}),
    case(**{**base_body, 'YoIn': -0.1}),
    case(**{**base_body, 'Yf0': 1.5}),
    case(**{**base_body, 'Yo0': -0.2}),
    case(**{**base_body, 'Tin': 0}),
    case(**{**base_body, 'T0': -900}),
    case(**{**base_body, 'stoich': 0}),
    case(**{**base_body, 'dt': 0}),
    case(**{**base_body, 'steps': 0}),
    case(**{**base_body, 'steps': 2.5}),
    case(**{**base_body, 'bogus': 1}),
]
# missing-key refusals
for k in ['rho', 'mu', 'k', 'epsilon', 'preExponential', 'YfIn', 'T0', 'dt', 'steps']:
    kw = dict(base_body); del kw[k]
    bad.append(case(**kw))
for i, txt in enumerate(bad):
    rc, out, err = run(txt)
    ok(rc != 0, f'refusal {i} returned 0')
    ok('edc' in (out + err), f'refusal {i} message lacks edc')
    if rc != 0:
        refusals += 1

print(f'EDC checks={checks} failures={len(fails)} refusals={refusals}')
for m in fails[:30]:
    print('FAIL:', m)
sys.exit(1 if fails else 0)
