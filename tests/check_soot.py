#!/usr/bin/env python3
"""5.700 (P1 soot) independent checker for the acetylene two-equation kernel.

Rebuilds the ODE from the law in SootKernel.h with an independent RK4 in
Python, verifies closed-form limits (nucleation only; surface growth only;
oxidation only), Arrhenius temperature dependence, geometry identities and
loud refusal of malformed cases. No expected number is copied from C++.
"""
import math, os, subprocess, sys, tempfile

SOOT, CASE = sys.argv[1], sys.argv[2]
R = 8314.462618
PI = math.pi
checks = 0

def run(path):
    return subprocess.run([SOOT, path], capture_output=True, text=True)

def parse(out):
    kv, one = {}, {}
    for line in out.splitlines():
        if not line.startswith('soot:'):
            continue
        body = line.split(':', 1)[1].strip()
        parts = body.split()
        if ':' in line.split(':',1)[1] and body.startswith('initial'):
            pass
        # lines are "key value key value ..."; also "tEnd ... steps ..." etc.
        for i in range(0, len(parts)-1, 2):
            try:
                kv[parts[i]] = float(parts[i+1])
            except ValueError:
                # a marker token like "steps" with float should still parse; skip otherwise
                pass
    return kv

def ok(cond, msg):
    global checks
    checks += 1
    if not cond:
        raise SystemExit('FAIL: ' + msg)

def read_case(path):
    vals = {}
    for line in open(path):
        line = line.split('//')[0].strip()
        if not line or line in ('soot', '{', '}'):
            continue
        line = line.rstrip(';').strip()
        k, v = line.split(None, 1)
        vals[k] = float(v)
    return vals

def make(vals, tmp, name):
    path = os.path.join(tmp, name + '.dict')
    with open(path, 'w') as f:
        f.write('soot\n{\n')
        for k, v in vals.items():
            if k == 'steps':
                f.write('    %s %d;\n' % (k, int(v)))
            else:
                f.write('    %s %.17g;\n' % (k, v))
        f.write('}\n')
    return path

def diag(T, p, XC2, XO2, m, N, v):
    cC2 = XC2 * p / (R * T)
    cO = XO2 * p / (R * T)
    kN = math.exp(-v['E_nuc'] * 1000.0 / (R * T))
    kS = math.exp(-v['E_sg'] * 1000.0 / (R * T))
    kO = math.exp(-v['E_ox'] * 1000.0 / (R * T))
    fv = m / v['rhoSoot']
    dp = area = 0.0
    if m > 0 and N > 0:
        dp = (6.0 * fv / (PI * N)) ** (1.0/3.0)
        area = PI * N * dp * dp
    wn = v['A_nuc'] * kN * cC2
    ws = v['A_sg'] * kS * cC2 * area
    wo = v['A_ox'] * kO * cO * area
    return dict(cC2=cC2, cO2=cO, kN=kN, kS=kS, kO=kO, fv=fv, dp=dp,
                area=area, wn=wn, ws=ws, wo=wo)

def deriv(T, p, XC2, XO2, s, v):
    d = diag(T, p, XC2, XO2, s[0], s[1], v)
    m0 = v['rhoSoot'] * PI * v['dPrimary']**3 / 6.0
    return (d['wn'] + d['ws'] - d['wo'], d['wn'] / m0)

def integ(v, T=None):
    T = v['T'] if T is None else T
    s = (v.get('initialMassConc', 0.0), v.get('initialNumber', 0.0))
    dt, steps = v['dt'], int(v['steps'])
    for _ in range(steps):
        k1 = deriv(T, v['p'], v['XC2H2'], v['XO2'], s, v)
        s2 = (s[0] + 0.5*dt*k1[0], s[1] + 0.5*dt*k1[1])
        k2 = deriv(T, v['p'], v['XC2H2'], v['XO2'], s2, v)
        s3 = (s[0] + 0.5*dt*k2[0], s[1] + 0.5*dt*k2[1])
        k3 = deriv(T, v['p'], v['XC2H2'], v['XO2'], s3, v)
        s4 = (s[0] + dt*k3[0], s[1] + dt*k3[1])
        k4 = deriv(T, v['p'], v['XC2H2'], v['XO2'], s4, v)
        s = (max(0.0, s[0] + dt/6.0*(k1[0]+2*k2[0]+2*k3[0]+k4[0])),
             max(0.0, s[1] + dt/6.0*(k1[1]+2*k2[1]+2*k3[1]+k4[1])))
    return s

base = read_case(CASE)
r = run(CASE)
ok(r.returncode == 0, 'base case must run: ' + r.stderr)
o = parse(r.stdout)
T, p = base['T'], base['p']
m0 = base['rhoSoot'] * PI * base['dPrimary']**3 / 6.0
# Independent replay of the full coupled kernel.
sm, sN = integ(base)
d0 = diag(T, p, base['XC2H2'], base['XO2'],
          base.get('initialMassConc',0.0), base.get('initialNumber',0.0), base)
df = diag(T, p, base['XC2H2'], base['XO2'], sm, sN, base)
rel = lambda a,b: abs(a-b)/max(abs(a), abs(b), 1e-300)
ok(rel(o['massConc'], sm) < 1e-9, 'massConc replay %g vs %g' % (o['massConc'], sm))
ok(rel(o['number'], sN) < 1e-9, 'number replay %g vs %g' % (o['number'], sN))
ok(rel(o['cC2H2'], df['cC2']) < 1e-12 and rel(o['cO2'], df['cO2']) < 1e-12,
   'ideal gas concentrations')
ok(rel(o['mPrimary'], m0) < 1e-12, 'primary mass')
ok(rel(o['volumeFraction'], sm/base['rhoSoot']) < 1e-9, 'fv = m/rhoSoot')
ok(rel(o['meanDiameter'], df['dp']) < 1e-9, 'mean diameter geometry')
ok(rel(o['surfaceArea'], df['area']) < 1e-9, 'surface area geometry')
ok(rel(o['massYield'], sm/base['rhoSoot']) < 1e-9, 'massYield identity')
ok(rel(o['wNucFinal'], df['wn']) < 1e-9 and rel(o['wSgFinal'], df['ws']) < 1e-9
   and rel(o['wOxFinal'], df['wo']) < 1e-9, 'final rates replay')

with tempfile.TemporaryDirectory() as tmp:
    # 1. Nucleation only: dm/dt constant, N = (m-m_init)/m0 exactly.
    v = dict(base); v.update(A_sg=0.0, A_ox=0.0, XO2=0.0)
    rr = run(make(v, tmp, 'nuc')); ok(rr.returncode == 0, 'nuc-only runs')
    oo = parse(rr.stdout)
    d = diag(T, p, v['XC2H2'], 0.0, 0.0, 0.0, v)
    tend = v['dt'] * int(v['steps'])
    m_exact = v.get('initialMassConc',0.0) + d['wn'] * tend
    N_exact = v.get('initialNumber',0.0) + d['wn'] * tend / m0
    ok(rel(oo['massConc'], m_exact) < 1e-9, 'nucleation-only mass closed form')
    ok(rel(oo['number'], N_exact) < 1e-9, 'nucleation-only number closed form')
    ok(rel(oo['wOxFinal'], 0.0) < 1e-12 and rel(oo['wSgFinal'], 0.0) < 1e-12,
       'zero rates when pre-exponential is zero')

    # 2. Surface growth only with frozen N: dm/dt = c*m^(2/3),
    #    so m^(1/3)(t) = m0^(1/3) + c*t/3 exactly.
    v = dict(base); v.update(A_nuc=0.0, A_ox=0.0, XO2=0.0)
    v['initialMassConc'] = 1e-5; v['initialNumber'] = 1e14
    inits = (v['initialMassConc'], v['initialNumber'])
    B = v['A_sg'] * math.exp(-v['E_sg']*1000.0/(R*T)) * v['XC2H2'] * p/(R*T)
    # c = B * pi^(1/3)*6^(2/3) * N^(1/3) / rhoSoot^(2/3)
    c_sg = B * (PI**(1/3)) * (6**(2/3)) * (v['initialNumber']**(1/3)) \
           / (v['rhoSoot']**(2/3))
    rr = run(make(v, tmp, 'sg')); ok(rr.returncode == 0, 'sg-only runs')
    oo = parse(rr.stdout)
    m_exact = (inits[0]**(1/3) + c_sg * tend/3.0)**3
    ok(rel(oo['massConc'], m_exact) < 1e-5, 'surface-growth-only closed form %g vs %g'
       % (oo['massConc'], m_exact))
    ok(rel(oo['number'], inits[1]) < 1e-12, 'N frozen without nucleation')

    # 3. Oxidation only with frozen N: dm/dt = -c*m^(2/3),
    #    m^(1/3)(t) = m0^(1/3) - c*t/3 (chosen to stay positive).
    v = dict(base); v.update(A_nuc=0.0, A_sg=0.0)
    v['initialMassConc'] = 1e-3; v['initialNumber'] = 1e12
    v['dt'] = 1e-7; v['steps'] = 50
    inits = (v['initialMassConc'], v['initialNumber'])
    C = v['A_ox'] * math.exp(-v['E_ox']*1000.0/(R*T)) * v['XO2'] * p/(R*T)
    c_ox = C * (PI**(1/3)) * (6**(2/3)) * (v['initialNumber']**(1/3)) \
           / (v['rhoSoot']**(2/3))
    rr = run(make(v, tmp, 'ox')); ok(rr.returncode == 0, 'ox-only runs')
    oo = parse(rr.stdout)
    m_exact = (inits[0]**(1/3) - c_ox * v['dt']*int(v['steps'])/3.0)**3
    ok(m_exact > 0 and rel(oo['massConc'], m_exact) < 1e-5,
       'oxidation-only closed form %g vs %g' % (oo['massConc'], m_exact))
    ok(oo['massConc'] < inits[0], 'oxidation consumes mass')

    # 4. Temperature: Arrhenius exponent decays with T inside the solver's log.
    rr_lo = run(make(dict(base, T=1500.0), tmp, 'Tlo'))
    rr_hi = run(make(dict(base, T=2100.0), tmp, 'Thi'))
    lo, hi = parse(rr_lo.stdout), parse(rr_hi.stdout)
    kN_lo = math.exp(-base['E_nuc']*1000.0/(R*1500.0))
    kN_hi = math.exp(-base['E_nuc']*1000.0/(R*2100.0))
    ok(rel(lo['kNuc'], kN_lo) < 1e-9 and rel(hi['kNuc'], kN_hi) < 1e-9,
       'nucleation Arrhenius factor at two temperatures')
    ok(kN_hi > kN_lo and lo['cC2H2'] > hi['cC2H2'],
       'higher T raises exp(-E/RT) and lowers ideal-gas concentration')

    # 5. Zero initial cloud stays cloud-free when all pre-exponentials are zero.
    v = dict(base); v.update(A_nuc=0.0, A_sg=0.0, A_ox=0.0,
                             initialMassConc=0.0, initialNumber=0.0)
    rr = run(make(v, tmp, 'empty')); ok(rr.returncode == 0, 'empty soot runs')
    oo = parse(rr.stdout)
    ok(oo['massConc'] == 0.0 and oo['number'] == 0.0 and oo['surfaceArea'] == 0.0,
       'empty cloud stays identically zero')

    # 6. Loud refusals.
    bad = []
    b = dict(base); b['steps'] = 0; bad.append(('zero steps', b))
    b = dict(base); b['T'] = -1.0; bad.append(('negative T', b))
    b = dict(base); b['XC2H2'] = -0.1; bad.append(('negative XC2H2', b))
    b = dict(base); b['A_ox'] = -1.0; bad.append(('negative A_ox', b))
    b = dict(base); b['dt'] = 0.0; bad.append(('zero dt', b))
    for name, b in bad:
        rr = run(make(b, tmp, name.replace(' ', '_')))
        ok(rr.returncode != 0 and 'fatal' in rr.stderr.lower(),
           'must refuse ' + name)
    missing = os.path.join(tmp, 'missing.dict')
    open(missing, 'w').write('soot { T 1500.0; }\n')
    rr = run(missing)
    ok(rr.returncode != 0 and 'needs' in rr.stderr.lower(), 'must refuse missing keys')
    rr = run(os.path.join(tmp, 'no_block.dict'))
    # nonexistent file refusal
    ok(rr.returncode != 0, 'must refuse nonexistent input')

print('all %d soot judgments passed' % checks)
