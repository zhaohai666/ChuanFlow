#!/usr/bin/env python3
"""5.607 BOILING independent pure-stdlib checker for chflow-3d-boiling."""
import math, subprocess, sys, tempfile, os

EXE, BASE = sys.argv[1], sys.argv[2]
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
        if line.startswith('boiling:'):
            toks = line.split()[1:]
            i = 0
            while i + 1 < len(toks):
                vals[toks[i]] = toks[i + 1]
                i += 2
    return vals

def case(**kw):
    return 'boiling { ' + ' '.join(f'{k} {v};' for k, v in kw.items()) + ' }\n'

def py_boil(kw):
    rhoL, rhoV = kw['rhoL'], kw['rhoV']
    muL, muV = kw['muL'], kw['muV']
    kL, kV = kw['kL'], kw['kV']
    cpL, cpV = kw['cpL'], kw['cpV']
    hfg, sigma, dT, g = kw['hfg'], kw['sigma'], kw['deltaT'], kw['gravity']
    Csf = kw.get('Csf', 0.013)
    s = kw.get('s', 1.0)
    L = kw.get('L', 1.0)
    PrL = muL * cpL / kL
    PrV = muV * cpV / kV
    dRho = rhoL - rhoV
    qN = muL * hfg * math.sqrt(g * dRho / sigma) * (cpL * dT / (Csf * hfg * PrL ** s)) ** 3
    qCHF = 0.149 * hfg * math.sqrt(rhoV) * (sigma * g * dRho) ** 0.25
    hfgP = hfg + 0.4 * cpV * dT
    hFilm = 0.62 * (kV ** 3 * rhoV * dRho * g * hfgP / (muV * L * dT)) ** 0.25
    hCond = 0.943 * (kL ** 3 * rhoL * dRho * g * hfg / (muL * dT * L)) ** 0.25
    return dict(PrL=PrL, PrV=PrV, dRho=dRho, hfgPrime=hfgP, qNuc=qN, hNuc=qN / dT,
                qCHF=qCHF, qFilm=hFilm * dT, hFilm=hFilm, qCond=hCond * dT, hCond=hCond,
                ratioCHF=qN / qCHF)

BASE_KW = dict(rhoL=958.0, rhoV=0.6, muL=2.8e-4, muV=1.2e-5, kL=0.68, kV=0.025,
               cpL=4217.0, cpV=2030.0, hfg=2.25e6, sigma=0.059, deltaT=10.0,
               gravity=9.81, Csf=0.013, s=1.0, L=1.0)

# 1. base independent
p0 = subprocess.run([EXE, BASE], capture_output=True, text=True)
ok(p0.returncode == 0, 'base rc')
v = parse(p0.stdout)
ref = py_boil(BASE_KW)
for k in ['PrL', 'PrV', 'dRho', 'hfgPrime', 'qNuc', 'hNuc', 'qCHF', 'qFilm', 'hFilm',
          'qCond', 'hCond', 'ratioCHF']:
    ok(close(float(v[k]), ref[k], 3e-8, 1e-10), f'base {k} got {v[k]} ref {ref[k]}')
ok(float(v['qNuc']) < ref['qCHF'], 'base nucleate below CHF')
ok(float(v['qFilm']) > 0 and float(v['qCond']) > 0, 'base film/condensation positive')
ok(float(v['hNuc']) > float(v['hCond']) and float(v['hCond']) > float(v['hFilm']),
   'base heat transfer coefficient ordering')
ok(float(v['hfgPrime']) > float(v['hfg']), 'base superheated vapor enthalpy')

# 2. default Csf/s/L equal explicit
rc, out, _ = run(case(**{k: val for k, val in BASE_KW.items() if k not in ('Csf', 's', 'L')}))
ok(rc == 0, 'defaults rc')
vd = parse(out)
for k in ['qNuc', 'qCHF', 'qFilm', 'qCond', 'hNuc', 'hCond']:
    ok(close(float(vd[k]), float(v[k]), 1e-12), f'default {k} twin')

# 3. Rohsenow deltaT^3 scaling and Csf^-3
for mult, expect in [(2.0, 8.0), (0.5, 0.125)]:
    kw = dict(BASE_KW); kw['deltaT'] = 10.0 * mult
    rc, out, _ = run(case(**kw)); vv = parse(out)
    ok(close(float(vv['qNuc']), float(v['qNuc']) * expect, 1e-9), f'Rohsenow dT x{mult}')
# Csf x2 -> qNuc / 8, Pr exponent s x2 -> qNuc factor Pr^-2 (Csf same)
kw = dict(BASE_KW); kw['Csf'] = 0.026
rc, out, _ = run(case(**kw)); vv = parse(out)
ok(close(float(vv['qNuc']), float(v['qNuc']) / 8.0, 1e-9), 'Rohsenow Csf x2 -> /8')
kw = dict(BASE_KW); kw['s'] = 2.0
rc, out, _ = run(case(**kw)); vv = parse(out)
ok(close(float(vv['qNuc']), float(v['qNuc']) / float(v['PrL']) ** 3, 1e-9), 'Rohsenow s x2 -> Pr^-3')
# qCHF independent of dT/Csf/L, proportional to hfg and sqrt(rhoV)
kw = dict(BASE_KW); kw['deltaT'] = 20.0
rc, out, _ = run(case(**kw)); vv = parse(out)
ok(close(float(vv['qCHF']), float(v['qCHF']), 1e-12), 'Zuber CHF independent of dT')
kw = dict(BASE_KW); kw['rhoV'] = 2.4
rc, out, _ = run(case(**kw)); vv = parse(out)
ok(close(float(vv['qCHF']), py_boil(kw)['qCHF'], 1e-9), 'Zuber rhoV x4 independent')
kw = dict(BASE_KW); kw['hfg'] = 4.5e6
rc, out, _ = run(case(**kw)); vv = parse(out)
ok(close(float(vv['qCHF']), float(v['qCHF']) * 2.0, 1e-9), 'Zuber linear hfg')

# 4. Bromley film: explicit recompute for dT changes and L x2 -> hFilm/2^{1/4}
kw = dict(BASE_KW); kw['L'] = 2.0
rc, out, _ = run(case(**kw)); vv = parse(out)
ok(close(float(vv['hFilm']), float(v['hFilm']) / 2.0 ** 0.25, 1e-9), 'Bromley L x2')
kw = dict(BASE_KW); kw['muV'] = 2.4e-5
rc, out, _ = run(case(**kw)); vv = parse(out)
ok(close(float(vv['hFilm']), float(v['hFilm']) / 2.0 ** 0.25, 1e-9), 'Bromley muV x2')
kw = dict(BASE_KW); kw['cpV'] = 4060.0
rc, out, _ = run(case(**kw)); vv = parse(out)
ok(close(float(vv['hfgPrime']), 2.25e6 + 0.4 * 4060.0 * 10.0, 1e-9), 'Bromley hfgPrime cpV')
ok(close(float(vv['qFilm']), float(vv['hFilm']) * 10.0, 1e-12), 'Bromley qFilm=hFilm*dT')

# 5. Nusselt condensation: hCond ~ dT^-1/4, qCond ~ dT^3/4, L^-1/4
kw = dict(BASE_KW); kw['deltaT'] = 40.0
rc, out, _ = run(case(**kw)); vv = parse(out)
ok(close(float(vv['hCond']), float(v['hCond']) * 4.0 ** -0.25, 1e-9), 'Nusselt hCond dT^-1/4')
ok(close(float(vv['qCond']), float(v['qCond']) * 4.0 ** 0.75, 1e-9), 'Nusselt qCond dT^3/4')
kw = dict(BASE_KW); kw['L'] = 4.0
rc, out, _ = run(case(**kw)); vv = parse(out)
ok(close(float(vv['hCond']), float(v['hCond']) / 4.0 ** 0.25, 1e-9), 'Nusselt L x4')
kw = dict(BASE_KW); kw['rhoL'] = 1000.0; kw['rhoV'] = 40.0
rc, out, _ = run(case(**kw)); vv = parse(out); rr = py_boil(kw)
for k in ['qNuc', 'qCHF', 'qFilm', 'qCond']:
    ok(close(float(vv[k]), rr[k], 1e-8), f'state2 {k}')

# 6. refusals
bad = [
    'notBoil { rhoL 958; }\n',
    'boiling { rhoL 958; }\n',
]
for k in ['rhoL', 'rhoV', 'muL', 'muV', 'kL', 'kV', 'cpL', 'cpV', 'hfg', 'sigma', 'deltaT', 'gravity']:
    kw = dict(BASE_KW); del kw[k]
    bad.append(case(**kw))
for mod in [
    {'rhoL': 0}, {'rhoV': 0}, {'rhoL': 0.5, 'rhoV': 0.6}, {'muL': -1}, {'muV': 0},
    {'kL': 0}, {'kV': -0.1}, {'cpL': 0}, {'cpV': 0}, {'hfg': 0}, {'sigma': -1},
    {'deltaT': 0}, {'gravity': 0}, {'Csf': 0}, {'s': -1}, {'L': 0}, {'bogus': 1},
]:
    kw = dict(BASE_KW); kw.update(mod)
    bad.append(case(**kw))
for i, txt in enumerate(bad):
    rc, out, err = run(txt)
    ok(rc != 0, f'refusal {i} returned 0')
    ok('boiling' in (out + err), f'refusal {i} message lacks boiling')
    if rc != 0:
        refusals += 1

print(f'BOILING checks={checks} failures={len(fails)} refusals={refusals}')
for m in fails[:30]:
    print('FAIL:', m)
sys.exit(1 if fails else 0)
