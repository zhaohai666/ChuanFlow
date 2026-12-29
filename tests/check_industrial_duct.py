#!/usr/bin/env python3
"""5.703 (P1 industrial-scale registered case): chflow-piso-foam on a 1,000,000
cell duct (200 x 100 x 50). Checks mesh/face/volume ledger, one PISO step,
continuity, pressure/velocity finiteness, and the full spanwise profile count.

usage: check_industrial_duct.py <piso-foam> <case.dict>
"""
import math, re, subprocess, sys, time
if len(sys.argv) != 3:
    raise SystemExit(__doc__)
EXE, CASE = sys.argv[1], sys.argv[2]
checks = 0
fails = []

def ok(name, cond, detail=''):
    global checks
    checks += 1
    print(('ok:   ' if cond else 'FAIL: ') + name + ((' ' + detail) if detail else ''))
    if not cond:
        fails.append(name)

txt = open(CASE, encoding='utf-8').read()
m = re.search(r'cells\s*\(\s*(\d+)\s+(\d+)\s+(\d+)\s*\)', txt)
nx, ny, nz = map(int, m.groups())
cells = nx * ny * nz
mn = [float(x) for x in re.search(r'min\s*\(([^)]*)\)', txt).group(1).split()]
mx = [float(x) for x in re.search(r'max\s*\(([^)]*)\)', txt).group(1).split()]
vol = math.prod(mx[i] - mn[i] for i in range(3))
ok('registered dict is 1,000,000 cells', cells == 1_000_000, f'{nx}x{ny}x{nz}={cells}')
ok('registered dict is the 200x100x50 duct', (nx, ny, nz) == (200, 100, 50))
ok('registered dict runs one step (dt=endTime=0.02)',
   re.search(r'dt\s+0\.02\s*;', txt) and re.search(r'endTime\s+0\.02\s*;', txt))

internal = (nx - 1) * ny * nz + nx * (ny - 1) * nz + nx * ny * (nz - 1)
boundary = 2 * (ny * nz) + 2 * (nx * nz) + 2 * (nx * ny)
t0 = time.perf_counter()
r = subprocess.run([EXE, CASE], capture_output=True, text=True, timeout=240)
elapsed = time.perf_counter() - t0
blob = r.stdout + '\n' + r.stderr
ok('piso exits 0', r.returncode == 0, f'rc={r.returncode} in {elapsed:.2f}s')
ok('stderr clean', not r.stderr.strip(), r.stderr.strip()[-160:])

mm = re.search(r'mesh:\s*(\d+)\s+cells,\s*(\d+)\s+faces\s*\((\d+)\s+internal,\s*(\d+)\s+periodic\),\s*(\d+)\s+patches,\s*volume\s+([-+0-9.eE]+)', blob)
ok('mesh summary parsed', mm is not None, blob[:200] if mm is None else '')
if mm:
    mc, mf, mi, mp, mpat, mv = (int(mm.group(i)) if i < 6 else float(mm.group(i)) for i in range(1, 7))
    ok('mesh reports 1,000,000 cells', mc == cells, f'{mc}')
    ok('mesh reports analytic internal faces', mi == internal, f'{mi} vs {internal}')
    ok('mesh reports analytic total faces', mf == internal + boundary, f'{mf} vs {internal+boundary}')
    ok('mesh reports 6 patches, 0 periodic', mpat == 6 and mp == 0, f'patches={mpat} periodic={mp}')
    ok('mesh volume 0.25', abs(mv - vol) < 1e-9 * max(abs(vol), 1.0), f'{mv} vs {vol}')

mt = re.search(r'\[\w+\]\s+t\s+([-+0-9.eE]+)\s+uMax\s+([-+0-9.eE]+)\s+cont\s+([-+0-9.eE]+)\s+correctors\s+(\d+)', blob)
ok('time-step line parsed', mt is not None)
if mt:
    t, umax, cont, corr = float(mt.group(1)), float(mt.group(2)), float(mt.group(3)), int(mt.group(4))
    ok('time reaches endTime 0.02', abs(t - 0.02) < 1e-12, f'{t}')
    ok('uMax finite and plausible (0.049..0.051)',
       math.isfinite(umax) and 0.049 < umax < 0.051, f'{umax}')
    ok('worst continuity < 1e-8', math.isfinite(cont) and cont < 1e-8, f'{cont:.3e}')
    ok('corrector count in [1, 2]', 1 <= corr <= 2, f'{corr}')

mp = re.search(r'p range:\s*([-+0-9.eE]+)\s*\.\.\s*([-+0-9.eE]+)', blob)
ok('pressure range parsed', mp is not None)
if mp:
    pmin, pmax = float(mp.group(1)), float(mp.group(2))
    ok('pressure finite, non-negative, non-degenerate',
       math.isfinite(pmin) and math.isfinite(pmax) and pmin >= -1e-12 and pmax > pmin,
       f'{pmin:.3e}..{pmax:.3e}')
    ok('pressure span plausible for 0.05 m/s duct', 1e-4 < pmax - pmin < 0.01,
       f'span={pmax-pmin:.3e}')

md = re.search(r'piso done:\s*steps\s+(\d+)\s+endTime\s+([-+0-9.eE]+)\s+maxCorrectors\s+(\d+)\s+worstContinuity\s+([-+0-9.eE]+)', blob)
ok('piso done line parsed', md is not None)
if md:
    ok('exactly 1 step completed', int(md.group(1)) == 1, md.group(1))
    ok('done endTime 0.02', abs(float(md.group(2)) - 0.02) < 1e-12)
    ok('done worstContinuity < 1e-8 and matches time line',
       float(md.group(4)) < 1e-8 and (mt is None or abs(float(md.group(4)) - float(mt.group(3))) < 1e-15),
       f'{float(md.group(4)):.3e}')

prof = [(float(a), float(b)) for a, b in
        re.findall(r'profile y\s+([-+0-9.eE]+)\s+u\s+([-+0-9.eE]+)', blob)]
# The app prints the profile twice in this build; take the last ny rows.
ok('profile emitted at least ny samples', len(prof) >= ny, f'{len(prof)} vs {ny}')
last = prof[-ny:] if len(prof) >= ny else prof
ok('spanwise profile has ny=100 evenly spaced centres',
   len(last) == ny and all(abs(last[i][0] - (i + 0.5) * 0.5 / ny) < 1e-9 for i in range(len(last))),
   f'first={last[0][0] if last else None} last={last[-1][0] if last else None}')
ok('every profile velocity finite and bounded (0<u<0.06)',
   all(math.isfinite(u) and 0 < u < 0.06 for _, u in last),
   f'min={min((u for _,u in last), default=float("nan")):.6g} max={max((u for _,u in last), default=float("nan")):.6g}')
ok('no nan/inf token in stdout', not re.search(r'\b(nan|inf)\b', blob, re.I))

if fails:
    print('FAILED:', fails)
    raise SystemExit(1)
print(f'all {checks} industrial 1e6-cell duct judgments passed in {elapsed:.2f}s')
