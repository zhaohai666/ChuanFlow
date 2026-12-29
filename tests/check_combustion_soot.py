#!/usr/bin/env python3
"""5.700 (P1 soot): field-level soot post-pass on the solved combustion T field.

Independently replays the declared acetylene two-equation kernel (RK4) on
every printed cell temperature, rebuilds massMax/massMean/fvMax/numberMean,
cross-checks the hottest cell against the chflow-3d-soot point app, proves the
soot-free twin is bit-identical on all legacy combustion lines, and probes
loud refusals (no thermal, unknown/missing keys, bad dt/steps/mole fraction).

usage: check_combustion_soot.py <combustion-bin> <case.dict> <soot-bin> <no-thermal.dict>
"""
import math, os, re, subprocess, sys, tempfile

if len(sys.argv) != 5:
    raise SystemExit(__doc__)
EXE, CASE, POINT, NO_THERMAL = [os.path.abspath(x) for x in sys.argv[1:5]]
BASE = open(CASE, encoding='utf-8').read()
fails = []
checks = 0

def check(what, ok, detail=''):
    global checks
    checks += 1
    print(f"{'ok:  ' if ok else 'FAIL:'} {what}" + (f" ({detail})" if detail else ''))
    if not ok:
        fails.append(what)

def close(what, got, want, tol):
    ok = abs(got-want) <= tol*max(abs(want), 1e-30)
    check(what, ok, f'got={got:.12g} want={want:.12g}')

def body(txt):
    return '\n'.join(line.split('//')[0] for line in txt.splitlines())

def block(txt, key):
    m = re.search(r'\b' + re.escape(key) + r'\s*\{', txt)
    if not m: return ''
    start = m.end()-1; depth = 0
    for j in range(start, len(txt)):
        if txt[j] == '{': depth += 1
        elif txt[j] == '}':
            depth -= 1
            if depth == 0: return txt[start+1:j]
    return ''

def strip_block(txt, key):
    m = re.search(r'\b' + re.escape(key) + r'\s*\{', txt)
    if not m: return txt
    start = m.start(); depth = 0; end = None
    for j in range(m.end()-1, len(txt)):
        if txt[j] == '{': depth += 1
        elif txt[j] == '}':
            depth -= 1
            if depth == 0: end = j+1; break
    return txt[:start] + txt[end:] if end else txt

def scal(txt, key, default=None):
    m = re.search(r'\b' + re.escape(key) + r'\s+([-+0-9.eE]+)\s*;', txt)
    return float(m.group(1)) if m else default

def run(txt, tag, expect_fail=False):
    p = os.path.join(TD, tag + '.dict')
    open(p, 'w', encoding='utf-8').write(txt)
    r = subprocess.run([EXE, p], capture_output=True, text=True, cwd=TD)
    if expect_fail:
        return r
    if r.returncode != 0:
        raise SystemExit(f'arm {tag} failed rc={r.returncode}\n{r.stdout[-1500:]}\n{r.stderr[-1500:]}')
    cells, summ, legacy = {}, {}, {}
    for line in r.stdout.splitlines():
        m = re.search(r'combustion soot cell\s+(\d+):\s+T\s+([-+0-9.eE]+)\s+massConc\s+([-+0-9.eE]+)\s+number\s+([-+0-9.eE]+)\s+volumeFraction\s+([-+0-9.eE]+)', line)
        if m:
            cells[int(m.group(1))] = tuple(float(m.group(i)) for i in range(2, 6))
        elif 'combustion soot:' in line:
            for key in ('massMax', 'massMean', 'fvMax', 'numberMean', 'tEnd'):
                mm = re.search(r'\b' + key + r'\s+([-+0-9.eE]+)', line)
                if mm: summ[key] = float(mm.group(1))
            mm = re.search(r'\bcellAtMax\s+(\d+)', line)
            if mm: summ['cellAtMax'] = int(mm.group(1))
            for key in ('p', 'XC2H2', 'XO2'):
                mm = re.search(r'\b' + key + r'\s+([-+0-9.eE]+)', line)
                if mm: summ[key] = float(mm.group(1))
        for tagline in ('combustion summary:', 'combustion flux:', 'combustion thermal:', 'combustion balance:'):
            if tagline in line: legacy[tagline] = line.strip()
    return cells, summ, legacy, ('combustion soot' in r.stdout.lower())

FB = body(BASE)
SB = block(FB, 'soot')
P = scal(SB, 'p'); XC2 = scal(SB, 'XC2H2'); XO2 = scal(SB, 'XO2')
RHOS = scal(SB, 'rhoSoot', 1800.0); DP = scal(SB, 'dPrimary', 2e-8)
AN = scal(SB, 'A_nuc'); EN = scal(SB, 'E_nuc')
AS = scal(SB, 'A_sg'); ES = scal(SB, 'E_sg')
AO = scal(SB, 'A_ox'); EO = scal(SB, 'E_ox')
M0 = scal(SB, 'initialMassConc', 0.0); N0 = scal(SB, 'initialNumber', 0.0)
DT = scal(SB, 'dt'); STEPS = int(scal(SB, 'steps'))
TEND = DT * STEPS
R = 8314.462618; PI = math.pi
mPrimary = RHOS * PI * DP**3 / 6.0

BL = block(FB, 'block')
cellsg = re.search(r'cells\s*\(([^)]*)\)', BL).group(1).split()
NX = int(cellsg[0]); NY = int(cellsg[1]); NZ = int(cellsg[2])
lo = [float(x) for x in re.search(r'min\s*\(([^)]*)\)', BL).group(1).split()]
hi = [float(x) for x in re.search(r'max\s*\(([^)]*)\)', BL).group(1).split()]
VOL = (hi[0]-lo[0])/NX * (hi[1]-lo[1]) * (hi[2]-lo[2])

def diag(T, m, N):
    cC2 = XC2 * P / (R*T); cO = XO2 * P / (R*T)
    kN = math.exp(-EN*1000.0/(R*T)); kS = math.exp(-ES*1000.0/(R*T)); kO = math.exp(-EO*1000.0/(R*T))
    fv = m / RHOS; dp = area = 0.0
    if m > 0 and N > 0:
        dp = (6.0*fv/(PI*N))**(1.0/3.0); area = PI*N*dp*dp
    return dict(cC2=cC2, cO=cO, kN=kN, kS=kS, kO=kO, fv=fv, dp=dp, area=area,
                wn=AN*kN*cC2, ws=AS*kS*cC2*area, wo=AO*kO*cO*area)

def deriv(T, m, N):
    d = diag(T, m, N)
    return (d['wn']+d['ws']-d['wo'], d['wn']/mPrimary)

def replay(T):
    s = (max(M0, 0.0), max(N0, 0.0))
    for _ in range(STEPS):
        k1 = deriv(T, *s)
        k2 = deriv(T, s[0]+0.5*DT*k1[0], s[1]+0.5*DT*k1[1])
        k3 = deriv(T, s[0]+0.5*DT*k2[0], s[1]+0.5*DT*k2[1])
        k4 = deriv(T, s[0]+DT*k3[0], s[1]+DT*k3[1])
        s = (max(0.0, s[0]+DT/6.0*(k1[0]+2*k2[0]+2*k3[0]+k4[0])),
             max(0.0, s[1]+DT/6.0*(k1[1]+2*k2[1]+2*k3[1]+k4[1])))
    return s

with tempfile.TemporaryDirectory(prefix='cf_combustion_soot_') as TD:
    cells, summ, legacy, saw_soot = run(BASE, 'main')
    check('one soot record for every cell', len(cells) == NX, f'{len(cells)} of {NX}')
    # Independent replay on every printed T.
    worst_m = worst_n = worst_fv = 0.0
    for c, (T, m, N, fv) in cells.items():
        rm, rN = replay(T)
        dg = diag(T, rm, rN)
        worst_m = max(worst_m, abs(m-rm)/max(abs(rm), 1e-30))
        worst_n = max(worst_n, abs(N-rN)/max(abs(rN), 1e-30))
        worst_fv = max(worst_fv, abs(fv-dg['fv'])/max(abs(dg['fv']), 1e-30))
    check('every cell massConc = independent RK4 on its T', worst_m < 1e-8, f'worst rel {worst_m:.3e}')
    check('every cell number = independent RK4 on its T', worst_n < 1e-8, f'worst rel {worst_n:.3e}')
    check('every cell volumeFraction = mass/rhoSoot', worst_fv < 1e-8, f'worst rel {worst_fv:.3e}')

    # Ledger identities from the mesh.
    masses = [v[1] for v in cells.values()]
    m_max = max(masses); m_mean = sum(VOL*m for m in masses)/(NX*VOL)
    n_mean = sum(VOL*v[2] for v in cells.values())/(NX*VOL)
    fv_max = max(v[3] for v in cells.values())
    close('massMax = max over the cell field', summ['massMax'], m_max, 1e-9)
    close('massMean = volume-weighted mean', summ['massMean'], m_mean, 1e-9)
    close('numberMean = volume-weighted mean', summ['numberMean'], n_mean, 1e-9)
    close('fvMax = max over the cell field', summ['fvMax'], fv_max, 1e-9)
    close('tEnd = dt*steps', summ['tEnd'], TEND, 1e-12)
    cmax = max(cells.items(), key=lambda kv: kv[1][1])[0]
    check('cellAtMax is the argmax of massConc', summ.get('cellAtMax') == cmax,
          f"got {summ.get('cellAtMax')} want {cmax}")
    check('the soot field is non-uniform (rides the T field)',
          m_max > 1.002*min(masses), f'max {m_max:.6g} min {min(masses):.6g}')

    # Cross-app: hottest cell == chflow-3d-soot point kernel.
    T_hot, m_hot, n_hot, fv_hot = cells[cmax]
    pd = os.path.join(TD, 'point.dict')
    open(pd, 'w', encoding='utf-8').write(
        'soot\n{\n' + ''.join(f'    {k} {v};\n' for k, v in [
            ('T', repr(T_hot)), ('p', repr(P)), ('XC2H2', repr(XC2)), ('XO2', repr(XO2)),
            ('rhoSoot', repr(RHOS)), ('dPrimary', repr(DP)), ('A_nuc', repr(AN)),
            ('E_nuc', repr(EN)), ('A_sg', repr(AS)), ('E_sg', repr(ES)),
            ('A_ox', repr(AO)), ('E_ox', repr(EO)), ('initialMassConc', repr(M0)),
            ('initialNumber', repr(N0)), ('dt', repr(DT)), ('steps', str(STEPS))]) + '}\n')
    rp = subprocess.run([POINT, pd], capture_output=True, text=True)
    check('point app runs on the hottest cell', rp.returncode == 0, rp.stderr)
    def pk(key):
        m = re.search(r'\b' + key + r'\s+([-+0-9.eE]+)', rp.stdout)
        return float(m.group(1))
    close('hottest cell matches point app massConc', m_hot, pk('massConc'), 1e-9)
    close('hottest cell matches point app number', n_hot, pk('number'), 1e-9)
    close('hottest cell matches point app fv', fv_hot, pk('volumeFraction'), 1e-9)

    # Opt-in: removing soot{} leaves legacy combustion lines bit-identical.
    twin_txt = strip_block(BASE, 'soot')
    _, _, legacy0, twin_saw_soot = run(twin_txt, 'twin')
    check('soot-free twin emits no soot lines', not twin_saw_soot and saw_soot)
    check('soot-free twin legacy lines bit-identical',
          legacy == legacy0,
          f'{len(legacy)} legacy lines compared')

    # Loud refusals.
    no_th = open(NO_THERMAL, encoding='utf-8').read()
    soot_only = '\nsoot\n{' + SB + '}\n'
    r = run(no_th + soot_only, 'no_thermal', expect_fail=True)
    check('refuses soot without solved thermal field',
          r.returncode != 0 and 'thermal' in r.stderr.lower() and 'error' in r.stderr.lower())
    def bad_variant(tag, fn, why):
        txt = fn(BASE)
        r = run(txt, tag, expect_fail=True)
        check('refuses ' + why, r.returncode != 0 and 'error' in r.stderr.lower(), r.stderr.strip()[-120:])
    bad_variant('unknown', lambda s: s.replace('p             1.0e5;', 'p 1.0e5; bogus 1;', 1), 'unknown soot key')
    bad_variant('missing', lambda s: re.sub(r'\bp\s+1\.0e5\s*;', '', s, count=1), 'missing p')
    bad_variant('bad_dt', lambda s: s.replace('dt            1.0e-6;', 'dt 0.0;', 1), 'zero dt')
    bad_variant('bad_steps', lambda s: s.replace('steps         100;', 'steps 0;', 1), 'zero steps')
    bad_variant('neg_A', lambda s: s.replace('A_ox          1.0e-3;', 'A_ox -1.0;', 1), 'negative A_ox')
    bad_variant('neg_X', lambda s: s.replace('XC2H2         0.05;', 'XC2H2 -0.05;', 1), 'negative XC2H2')

if fails:
    print('FAILED:', fails)
    raise SystemExit(1)
print(f'all {checks} combustion field soot judgments passed')
