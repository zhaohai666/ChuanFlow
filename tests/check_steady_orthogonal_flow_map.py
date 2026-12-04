#!/usr/bin/env python3
"""PIPESIM-style orthogonal composition: flow map × holdup law × forced regime.

The old kernel treated `flowPattern` and `correlation` as mutually exclusive.
The vendor model's `BBOTD` combination proves the simulator design is orthogonal instead: Beggs-
Brill Original is the HOLDUP LAW and Taitel-Dukler is the FLOW MAP. ChuanFlow
now carries three independent axes:

  * `correlation`      -- which published holdup law prices the pipe;
  * `flowPatternMap`   -- which map produces the regime a regime-consuming
                          family dispatches on: beggsBrill, taitelDukler,
                          dunsRos, orkiszewski, eaton, mukherjeeBrill or
                          govierAziz;
  * `flowPattern`      -- the manual regime override on that map axis.

This checker drives the real steady executable with one-pipe dictionaries
derived from the shipped 5.85 case and asserts:

  * the absent map is still the 5.85 path: no new token on the pipe line;
  * explicit `flowPatternMap beggsBrill` prices the same lambda / HL / dp;
  * `correlation beggsBrill + flowPatternMap taitelDukler` (BBOTD) is ACCEPTED,
    reports `flowMap taitelDukler` plus the raw TD regime, and translates that
    raw verdict into the Beggs-Brill regime set the holdup dispatches on;
  * the TD map actually moves a regime-consuming family's physics, while a
    non-regime-consuming family (Hagedorn-Brown) keeps its HL/dp bit for bit:
    the map is orthogonal, not a second holdup law;
  * the Duns-Ros / Orkiszewski / Eaton maps, lifted from their own holdup
    families' published criteria, report their own raw vocabulary, are
    translated into the BB regime set, reprice the holdup at operating points
    where they disagree with the BB map, and stay inert on Hagedorn-Brown;
  * Orkiszewski reads its vertical L_B/L_S/L_M boundaries on an uphill pipe;
  * the Mukherjee-Brill map (transcribed from the publication, the one map
    the kernel did not already carry) reads a downhill stratified verdict and
    thereby reaches the third published MB holdup set, while leaving the
    uphill law and non-regime-reading families bit for bit;
  * the Govier-Aziz chart (the vendor's constants) disagrees with
    the BB map at a low rate and sends its annular-mist verdict into the GA
    holdup's no-slip branch on an uphill pipe;
  * a manual `flowPattern` still wins over the selected map and is reported;
  * unknown map words, a map on a single-phase network, and the map key on the
    transient / two-fluid / nodal rows are refused loudly.

usage: check_steady_orthogonal_flow_map.py <steady-exe> <5.85-case.dict> \\
        [<transient-exe> <twofluid-exe> <nodal-exe>]
"""
import os
import re
import subprocess
import sys
import tempfile

if len(sys.argv) < 3:
    raise SystemExit(__doc__)

STEADY, CASE = sys.argv[1], os.path.abspath(sys.argv[2])
TRANSIENT = sys.argv[3] if len(sys.argv) > 3 else None
TWOFLUID = sys.argv[4] if len(sys.argv) > 4 else None
NODAL = sys.argv[5] if len(sys.argv) > 5 else None
HERE = os.path.dirname(os.path.abspath(__file__))
SRC = open(CASE, encoding='utf-8').read()

fails = []


def check(name, cond, detail=''):
    print(f"{'ok:  ' if cond else 'FAIL:'} {name} {detail}")
    if not cond:
        fails.append(name)


def near(a, b, rtol):
    return abs(a - b) / max(abs(b), 1e-300) <= rtol


def block(src, key):
    m = re.search(r'\b' + re.escape(key) + r'\s*\{', src)
    if not m:
        raise SystemExit(f'case has no {key}{{}} block')
    start = m.end() - 1
    depth = 0
    for j in range(start, len(src)):
        if src[j] == '{':
            depth += 1
        elif src[j] == '}':
            depth -= 1
            if depth == 0:
                return src[start + 1:j]
    raise SystemExit(f'unterminated {key}{{}} block')


def run_text(body, exe=None):
    with tempfile.TemporaryDirectory() as tmp:
        path = os.path.join(tmp, 'orthogonal.dict')
        with open(path, 'w', encoding='utf-8') as fh:
            fh.write(body)
        proc = subprocess.run([exe or STEADY, path], capture_output=True,
                              text=True, cwd=tmp)
    out = (proc.stdout + proc.stderr).strip()
    if proc.returncode != 0 or 'steady solved' not in out:
        raise SystemExit(f'solver failed rc={proc.returncode}\n{out}')
    return out


def parse_pipe(out):
    """Parse one `pipe P ...` line. `mapRegime <name> FORCED` carries a third
    token; every other key is a plain key/value pair."""
    line = next((ln.replace('[chflow]', '').strip()
                 for ln in out.splitlines()
                 if ln.replace('[chflow]', '').strip().startswith('pipe ')),
                None)
    if line is None:
        raise SystemExit(f'no pipe line in:\n{out}')
    toks = line.split()
    d = {}
    i = 2
    while i < len(toks):
        t = toks[i]
        if t == 'mapRegime':
            d[t] = toks[i + 1]
            i += 3
            continue
        d[t] = toks[i + 1]
        i += 2
    return d, line


# One horizontal pipe with the shipped fluid / terminal. `flowPatternMap` is
# patched into the same pipe body so every arm shares the identical PVT,
# rate, geometry and boundary pressure.
FLUID = block(SRC, 'fluid')
OUTLET = re.search(r'Outlet\s*\{\s*pressure\s+([0-9.eE+-]+)', SRC).group(1)


def case(decl, rate='0.004', elev='0'):
    return f'''
fluid {{ {FLUID} }}
nodes {{ W {{}}; Outlet {{ pressure {OUTLET}; }} }}
pipes {{ P {{ from W; to Outlet; length 500; diameter 0.08;
    roughness 4.6e-5; elevation {elev};{decl} }} }}
sources {{ s {{ node W; rate {rate}; }} }}
solve {{ maxIter 200; tol 1e-10; }}
'''


base_f, base_line = parse_pipe(run_text(case('')))
explicit_f, _ = parse_pipe(run_text(case(' flowPatternMap beggsBrill;')))
td_f, td_line = parse_pipe(run_text(case(
    ' correlation beggsBrill; flowPatternMap taitelDukler;')))
hb_f, hb_line = parse_pipe(run_text(case(' correlation hagedornBrown;')))
hbtd_f, hbtd_line = parse_pipe(run_text(case(
    ' correlation hagedornBrown; flowPatternMap taitelDukler;')))
# Force a regime DIFFERENT from the TD translation so the override's effect
# is unambiguous whatever raw map verdict this geometry happens to produce.
TD_TO_BB = {'stratified': 'segregated', 'wavy': 'segregated',
            'intermittent': 'intermittent', 'dispersed': 'distributed',
            'annular-mist': 'distributed'}
forced_code = 0 if TD_TO_BB[td_f['mapRegimeRaw']] != 'segregated' else 3
forced_name = 'segregated' if forced_code == 0 else 'distributed'
forced_f, forced_line = parse_pipe(run_text(case(
    ' correlation beggsBrill; flowPatternMap taitelDukler; '
    f'flowPattern {forced_code};')))


check('absent flowPatternMap prints no new token',
      'flowMap' not in base_line and 'mapRegimeRaw' not in base_line,
      base_line[:110])
check('absent and explicit beggsBrill map price identically',
      all(near(float(explicit_f[k]), float(base_f[k]), 1e-12)
          for k in ('lambda', 'Nfr', 'HL', 'v', 'dp')),
      f"HL {explicit_f['HL']} vs {base_f['HL']}, dp {explicit_f['dp']} vs {base_f['dp']}")
check('BBOTD combination is accepted with an orthogonality readout',
      td_f.get('flowMap') == 'taitelDukler'
      and td_f.get('mapRegimeRaw') in ('stratified', 'wavy', 'intermittent',
                                       'dispersed', 'annular-mist'),
      td_line[:170])

check('TD map verdict is translated into the BB regime the holdup consumes',
      td_f.get('oRegime') == TD_TO_BB[td_f['mapRegimeRaw']],
      f"{td_f.get('mapRegimeRaw')} -> {td_f.get('oRegime')}")
check('the TD map reprices a regime-consuming holdup law',
      not near(float(td_f['HL']), float(base_f['HL']), 1e-4)
      or td_f['oRegime'] != base_f['oRegime'],
      f"HL {td_f['HL']} vs {base_f['HL']}, "
      f"regime {td_f['oRegime']} vs {base_f['oRegime']}")
check('the same map is inert on a family that reads no regime',
      hbtd_f.get('flowMap') == 'taitelDukler'
      and near(float(hbtd_f['HL']), float(hb_f['HL']), 1e-12)
      and near(float(hbtd_f['dp']), float(hb_f['dp']), 1e-12),
      f"HL {hbtd_f['HL']} vs {hb_f['HL']}")
check('a manual flowPattern still wins over the selected map',
      forced_f.get('oRegime') == forced_name
      and forced_f.get('mapRegimeRaw') == td_f.get('mapRegimeRaw')
      and not near(float(forced_f['HL']), float(td_f['HL']), 1e-4),
      f"{forced_f.get('oRegime')} / {forced_f.get('mapRegimeRaw')}, "
      f"HL {forced_f['HL']} vs {td_f['HL']}")

# --- the three maps lifted from their own holdup families --------------------
# Raw vocabularies and the relabelling into the Beggs-Brill dispatch set,
# copied from the kernel's flowPatternMapToBeggsBrillRegime / ...RegimeName.
MAP_RAW = {
    'dunsRos': ('region1', 'region2', 'region3'),
    'orkiszewski': ('bubble', 'slug', 'transition', 'mist'),
    'eaton': ('stratified', 'transition', 'plug', 'slug', 'annular'),
}
MAP_TO_BB = {
    'dunsRos': {'region1': 'intermittent', 'region2': 'intermittent',
                'region3': 'distributed'},
    'orkiszewski': {'bubble': 'intermittent', 'slug': 'intermittent',
                    'transition': 'transition', 'mist': 'distributed'},
    'eaton': {'stratified': 'segregated', 'transition': 'transition',
              'plug': 'intermittent', 'slug': 'intermittent',
              'annular': 'distributed'},
}
# Operating points where each map DISAGREES with the BB verdict, so a changed
# HL proves the map really drives the dispatch rather than being decorative:
#   rate 0.0004 horizontal: BB says transition, DR region I / ORK bubble say
#   intermittent;  rate 0.03 horizontal: BB says distributed, Eaton plug says
#   intermittent.
LOW, HIGH = '0.0004', '0.03'
low_base, _ = parse_pipe(run_text(case('', LOW)))
high_base, _ = parse_pipe(run_text(case('', HIGH)))
check('divergence probe: BB is transition at the low rate',
      low_base.get('oRegime') == 'transition', low_base.get('oRegime'))
check('divergence probe: BB is distributed at the high rate',
      high_base.get('oRegime') == 'distributed', high_base.get('oRegime'))

for word, rate, base in (('dunsRos', LOW, low_base),
                         ('orkiszewski', LOW, low_base),
                         ('eaton', HIGH, high_base)):
    f, line = parse_pipe(run_text(case(f' flowPatternMap {word};', rate)))
    check(f'{word}: reports the declared map', f.get('flowMap') == word,
          line[:160])
    check(f'{word}: raw regime is in its own vocabulary',
          f.get('mapRegimeRaw') in MAP_RAW[word], str(f.get('mapRegimeRaw')))
    check(f'{word}: raw verdict is relabelled into the BB regime set',
          f.get('oRegime') == MAP_TO_BB[word].get(f.get('mapRegimeRaw')),
          f"{f.get('mapRegimeRaw')} -> {f.get('oRegime')}")
    check(f'{word}: reprices a regime-consuming holdup law',
          f['oRegime'] != base['oRegime']
          and not near(float(f['HL']), float(base['HL']), 1e-4),
          f"HL {f['HL']} vs {base['HL']}, regime {f['oRegime']} vs {base['oRegime']}")
    # the same map on a family that reads no regime: bit for bit inert
    hb, _ = parse_pipe(run_text(case(' correlation hagedornBrown;', rate)))
    hbm, _ = parse_pipe(run_text(case(
        f' correlation hagedornBrown; flowPatternMap {word};', rate)))
    check(f'{word}: inert on a family that reads no regime',
          hbm.get('flowMap') == word
          and near(float(hbm['HL']), float(hb['HL']), 1e-12)
          and near(float(hbm['dp']), float(hb['dp']), 1e-12),
          f"HL {hbm['HL']} vs {hb['HL']}")

# Orkiszewski is a vertical-upflow map: on an uphill pipe it must read the
# L_B / L_S / L_M boundaries rather than sit on its out-of-scope default.
ork_up, ork_up_line = parse_pipe(run_text(case(
    ' flowPatternMap orkiszewski;', LOW, '500')))
ork_hb_up, _ = parse_pipe(run_text(case(
    ' correlation hagedornBrown; flowPatternMap orkiszewski;', LOW, '500')))
check('orkiszewski reads its vertical boundaries on an uphill pipe',
      ork_up.get('mapRegimeRaw') == 'slug'
      and ork_up.get('oRegime') == 'intermittent', ork_up_line[:160])
check('orkiszewski is still inert on Hagedorn-Brown uphill',
      near(float(ork_hb_up['HL']), float(parse_pipe(run_text(case(
          ' correlation hagedornBrown;', LOW, '500')))[0]['HL']), 1e-12))

# every map word composes with a manual flowPattern override as well
ork_forced, _ = parse_pipe(run_text(case(
    ' flowPatternMap orkiszewski; flowPattern 0;', LOW, '500')))
check('a manual flowPattern wins over the Orkiszewski map',
      ork_forced.get('oRegime') == 'segregated'
      and ork_forced.get('mapRegimeRaw') == 'slug'
      and 'mapRegime intermittent FORCED' in run_text(case(
          ' flowPatternMap orkiszewski; flowPattern 0;', LOW, '500')),
      str({k: ork_forced.get(k) for k in ('oRegime', 'mapRegimeRaw')}))

# --- the Mukherjee-Brill map: the one map the kernel did NOT already carry --
# The MB holdup law ships with three published coefficient sets but, without
# the map, a downhill segment can only reach "other downhill". The vendor's own
# regime vocabulary (MB BUBBLE / SLUG / STRATIFIED / MIST)
# carries the same four published transitions (Brill & Mukherjee 1999 Eqs.
# 4.128 / 4.130 / 4.131 / 4.133, 30 deg downhill split), so the map is
# transcribed from the publication and the third set becomes reachable.
MB_RAW = ('stratified', 'annular', 'slug', 'bubble')
MB_TO_BB = {'stratified': 'segregated', 'annular': 'distributed',
            'slug': 'intermittent', 'bubble': 'distributed'}
# 500 m at -100 m elevation is -11.3 deg: the shallow-downhill branch. At the
# low rate the map reads stratified, which is exactly the branch that selects
# the published "downhill stratified" holdup set.
MB_DOWN = ('0.0004', '-100')
mb_none, _ = parse_pipe(run_text(case(' correlation mukherjeeBrill;', *MB_DOWN)))
mb_map, mb_line = parse_pipe(run_text(case(
    ' correlation mukherjeeBrill; flowPatternMap mukherjeeBrill;', *MB_DOWN)))
check('mukherjeeBrill: reports the declared map and its raw stratified verdict',
      mb_map.get('flowMap') == 'mukherjeeBrill'
      and mb_map.get('mapRegimeRaw') == 'stratified', mb_line[:170])
check('mukherjeeBrill: raw verdict is relabelled into the BB regime set',
      mb_map.get('oRegime') == MB_TO_BB.get(mb_map.get('mapRegimeRaw')),
      f"{mb_map.get('mapRegimeRaw')} -> {mb_map.get('oRegime')}")
check('mukherjeeBrill: a downhill stratified verdict reaches the third '
      'published holdup set (HL and dp move)',
      not near(float(mb_map['HL']), float(mb_none['HL']), 1e-4)
      and not near(float(mb_map['dp']), float(mb_none['dp']), 1e-4),
      f"HL {mb_map['HL']} vs {mb_none['HL']}, dp {mb_map['dp']} vs {mb_none['dp']}")
# uphill: the uphill set is used regardless of the verdict, so the map must
# leave the MB law bit for bit (slug -> intermittent, same as the BB map here)
mb_up_none, _ = parse_pipe(run_text(case(' correlation mukherjeeBrill;',
                                         '0.004', '500')))
mb_up_map, mb_up_line = parse_pipe(run_text(case(
    ' correlation mukherjeeBrill; flowPatternMap mukherjeeBrill;', '0.004',
    '500')))
check('mukherjeeBrill: uphill verdict is slug and the law is bit for bit '
      'unchanged (uphill set does not read the verdict)',
      mb_up_map.get('mapRegimeRaw') == 'slug'
      and mb_up_map.get('oRegime') == 'intermittent'
      and near(float(mb_up_map['HL']), float(mb_up_none['HL']), 1e-12)
      and near(float(mb_up_map['dp']), float(mb_up_none['dp']), 1e-12),
      f"HL {mb_up_map['HL']} vs {mb_up_none['HL']}")
# the same downhill map on a family that reads no regime: bit for bit inert
hb_down, _ = parse_pipe(run_text(case(' correlation hagedornBrown;', *MB_DOWN)))
hb_down_mb, _ = parse_pipe(run_text(case(
    ' correlation hagedornBrown; flowPatternMap mukherjeeBrill;', *MB_DOWN)))
check('mukherjeeBrill: inert on a family that reads no regime',
      hb_down_mb.get('flowMap') == 'mukherjeeBrill'
      and near(float(hb_down_mb['HL']), float(hb_down['HL']), 1e-12)
      and near(float(hb_down_mb['dp']), float(hb_down['dp']), 1e-12),
      f"HL {hb_down_mb['HL']} vs {hb_down['HL']}")
# and on the Beggs-Brill law it composes like every other map
bb_mb, bb_line = parse_pipe(run_text(case(' flowPatternMap mukherjeeBrill;',
                                          *MB_DOWN)))
check('mukherjeeBrill composes with the Beggs-Brill law',
      bb_mb.get('flowMap') == 'mukherjeeBrill'
      and bb_mb.get('oRegime') == 'segregated', bb_line[:170])


def refuses(label, body, want, exe=None):
    with tempfile.TemporaryDirectory() as tmp:
        path = os.path.join(tmp, 'reject.dict')
        with open(path, 'w', encoding='utf-8') as fh:
            fh.write(body)
        proc = subprocess.run([exe or STEADY, path], capture_output=True,
                              text=True, cwd=tmp)
    out = (proc.stdout + proc.stderr).strip()
    check(f'refused: {label}', proc.returncode != 0 and want in out,
          out.splitlines()[-1][:150] if out else 'no message')


refuses('an unknown flowPatternMap word',
        case(' flowPatternMap dukler;'), 'unknown flowPatternMap')
# --- the Govier-Aziz chart: the vendor's the GA chart routine constants -----------------
# `the GA chart routine`'s 13 constants are fixed inthe vendor model and its branch
# skeleton matches the printed
# B1/B2/B3 transitions. On this low-rate horizontal state the BB map says
# transition while the GA chart says slug, so the map really reprices.
GA_RAW = ('bubble', 'slug', 'transition', 'annular-mist')
GA_TO_BB = {'bubble': 'intermittent', 'slug': 'intermittent',
            'transition': 'transition', 'annular-mist': 'distributed'}
ga_base, _ = parse_pipe(run_text(case('', LOW)))
ga_map, ga_line = parse_pipe(run_text(case(
    ' flowPatternMap govierAziz;', LOW)))
check('govierAziz: reports the declared map and its raw slug verdict',
      ga_map.get('flowMap') == 'govierAziz'
      and ga_map.get('mapRegimeRaw') in GA_RAW
      and ga_map.get('mapRegimeRaw') == 'slug', ga_line[:170])
check('govierAziz: raw verdict is relabelled into the BB regime set',
      ga_map.get('oRegime') == GA_TO_BB.get(ga_map.get('mapRegimeRaw')),
      f"{ga_map.get('mapRegimeRaw')} -> {ga_map.get('oRegime')}")
# Uphill high gas rate: the GA chart reads annular-mist and its own holdup
# family must take the no-slip content, while the same law without the map
# keeps the slug-unit-cell content.
GA_UP = ('0.03', '100')
ga_none_up, _ = parse_pipe(run_text(case(
    ' correlation govierAziz;', *GA_UP)))
ga_mist_up, ga_mist_line = parse_pipe(run_text(case(
    ' correlation govierAziz; flowPatternMap govierAziz;', *GA_UP)))
check('govierAziz: uphill annular-mist verdict drives the GA holdup family',
      ga_mist_up.get('mapRegimeRaw') == 'annular-mist'
      and ga_mist_up.get('oRegime') == 'distributed'
      and not near(float(ga_mist_up['HL']), float(ga_none_up['HL']), 1e-4)
      and not near(float(ga_mist_up['dp']), float(ga_none_up['dp']), 1e-4),
      f"HL {ga_mist_up['HL']} vs {ga_none_up['HL']}, "
      f"dp {ga_mist_up['dp']} vs {ga_none_up['dp']}")
check('govierAziz: the BB-map law reprices on the divergent low-rate state',
      ga_map.get('oRegime') != ga_base.get('oRegime')
      and not near(float(ga_map['HL']), float(ga_base['HL']), 1e-4),
      f"HL {ga_map['HL']} vs {ga_base['HL']}")
# the same chart on a family that reads no regime: bit for bit inert
hb_ga, _ = parse_pipe(run_text(case(' correlation hagedornBrown;', LOW)))
hb_ga_map, _ = parse_pipe(run_text(case(
    ' correlation hagedornBrown; flowPatternMap govierAziz;', LOW)))
check('govierAziz: inert on a family that reads no regime',
      hb_ga_map.get('flowMap') == 'govierAziz'
      and near(float(hb_ga_map['HL']), float(hb_ga['HL']), 1e-12)
      and near(float(hb_ga_map['dp']), float(hb_ga['dp']), 1e-12),
      f"HL {hb_ga_map['HL']} vs {hb_ga['HL']}")
# a manual flowPattern still wins over the chart
ga_forced, ga_forced_line = parse_pipe(run_text(case(
    ' flowPatternMap govierAziz; flowPattern 0;', LOW)))
check('a manual flowPattern wins over the Govier-Aziz map',
      ga_forced.get('oRegime') == 'segregated'
      and ga_forced.get('mapRegimeRaw') == ga_map.get('mapRegimeRaw'),
      str({k: ga_forced.get(k) for k in ('oRegime', 'mapRegimeRaw')}))
refuses('an unimplemented flow-pattern-map word',
        case(' flowPatternMap noSlipMap;'), 'unknown flowPatternMap')
refuses('a map on a single-phase network', '''
fluid { rho 850; mu 0.1; }
nodes { W {}; Outlet { pressure 4.0e6; } }
pipes { P { from W; to Outlet; length 500; diameter 0.08;
    roughness 4.6e-5; elevation 0; flowPatternMap taitelDukler; } }
sources { s { node W; rate 0.004; } }
solve { maxIter 100; tol 1e-10; }
''', 'flow-pattern map on a single-phase network')

# The three rows that have no standalone map of their own must refuse the
# key rather than silently dropping it, exactly as they do for flowPattern.
for exe, case_name, tag in ((TRANSIENT, 'transientBetaMomentum', 'transient: pipe'),
                            (TWOFLUID, 'twoFluidPressureLaminar', 'twoFluid: pipe')):
    if not exe:
        continue
    other = open(os.path.join(HERE, 'cases', case_name, 'case.dict'),
                 encoding='utf-8').read()
    i = other.index('diameter')
    j = other.index(';', i) + 1
    refuses(f'flowPatternMap on the {case_name} row',
            other[:j] + ' flowPatternMap taitelDukler;' + other[j:], tag, exe)
if NODAL:
    other = open(os.path.join(HERE, 'cases', 'nodalVogel', 'case.dict'),
                 encoding='utf-8').read()
    key = '    elevation 2200;    // m, wellhead above the pay'
    if key not in other:
        raise SystemExit('probe: the nodalVogel well block moved')
    refuses('flowPatternMap on the nodal VLP well',
            other.replace(key, key + '\n    flowPatternMap taitelDukler;'),
            'nodal: ', NODAL)

if fails:
    raise SystemExit(f'orthogonal flow-map verification FAILED: {fails}')
print('flowPatternMap is an independent axis: BBOTD / DR / ORK / Eaton / MB / GA compose, '
      'each map verdict drives only regime-consuming holdup laws, and the '
      'default path is unchanged')
