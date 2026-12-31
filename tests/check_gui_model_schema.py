#!/usr/bin/env python3
"""5.726 (MSCHEMA) GUI model <-> kernel dictionary unified schema guard.

The GUI editor keeps a flat model (jetNozzleArea, controllerKp, ...); the
kernel reads nested blocks with its own key spellings. `modelSchema.js` is the
single table mapping every model field to its kernel destination. This checker
keeps that table honest against the real kernel sources and the real
serializer output:

  A  flat pipe destinations: every `block: null` schema key is a literal the
     steady network parser reads off the pipe dictionary (`pd.<getter>("K")`
     in src/1d/src/network.cpp);
  B  block destinations: every block path segment is a dictionary block the
     kernel opens (getDict / section literal) and every destination key is a
     literal the kernel reads (network.cpp for pipe-level blocks;
     pointElementsApp.cpp for the point-element blocks);
  C  coverage: every GUI model pipe field (ALL_DEVICE_FIELDS from editor.js
     plus the geometry/correlation/thermal-flag fields the serializers read)
     has a schema entry, and the schema has no orphan entry;
  D  serializer output: the real steady/transient serializer (driven through
     node) writes ONLY schema-flat keys inside a pipe entry, every emitted
     top-level block and nested pipe block is one the kernel opens, and no
     point-element field leaks flat into the pipe entry;
  E  refusals: mutated kernel source, mutated schema and mutated serializer
     output must each fail with the matching diagnostic.

usage: check_gui_model_schema.py <node-exe> <repo-root>
"""
import json
import os
import re
import subprocess
import sys

# ---- kernel source scanners ------------------------------------------------

PIPE_GETTER_RE = re.compile(
    r'\bpd\.(?:getScalar|getScalarOr|getWord|getWordOr|getScalarList|'
    r'getBoolOr|has|find|getDict)\(\s*"([A-Za-z0-9_]+)"')
ANY_KEY_RE = re.compile(
    r'\.(?:getScalar|getScalarOr|getWord|getWordOr|getScalarList|'
    r'getBoolOr|getIntOr|get|has|find)\(\s*"([A-Za-z0-9_]+)"')
BLOCK_RE = re.compile(
    r'(?:getDict\(\s*"([A-Za-z0-9_]+)"'
    r'|section\s*\(\s*caseDict\s*,\s*"([A-Za-z0-9_]+)"\))')

# GUI model pipe fields the serializers read that are not in ALL_DEVICE_FIELDS
# (geometry, per-pipe correlation/rheology, thermals flags/blocks, HX card).
EXTRA_MODEL_FIELDS = [
    'from', 'to', 'length', 'diameter', 'roughness', 'elevation',
    'correlation', 'flowPattern', 'flowPatternMap', 'hbGriffith',
    'flowIndex', 'consistency', 'yieldStress',
    'jouleThomsonEos', 'jouleThomsonEosSrk', 'wallHeatTransferSegments',
    'hxType', 'hxCapacity', 'hxTemperature', 'hxPosition',
]


def kernel_facts(network, transient, point):
    return {
        'pipe_keys': set(PIPE_GETTER_RE.findall(network)),
        'network_keys': set(ANY_KEY_RE.findall(network)),
        'transient_keys': set(ANY_KEY_RE.findall(transient)),
        'point_keys': set(ANY_KEY_RE.findall(point)),
        'network_blocks': {a or b for a, b in BLOCK_RE.findall(network)},
        'transient_blocks': {a or b for a, b in BLOCK_RE.findall(transient)},
        'point_blocks': {a or b for a, b in BLOCK_RE.findall(point)},
    }


def strip_comments(text):
    return '\n'.join(line.split('//')[0] for line in text.splitlines())


def parse_case_blocks(text):
    """Top-level blocks: name -> body (balanced braces, comments stripped)."""
    s = strip_comments(text)
    out = {}
    i, n = 0, len(s)
    while i < n:
        m = re.compile(r'([A-Za-z_]\w*)\s*\{').search(s, i)
        if not m:
            break
        depth = 1
        j = m.end()
        while j < n and depth > 0:
            if s[j] == '{':
                depth += 1
            elif s[j] == '}':
                depth -= 1
            j += 1
        if depth != 0:
            break
        out[m.group(1)] = s[m.end():j - 1]
        i = j
    return out


def parse_pipe_entries(pipes_body):
    """{pipe name: (flat keys, nested block names)} for one pipes{} body."""
    entries = {}
    s = pipes_body
    i, n = 0, len(s)
    pat = re.compile(r'([A-Za-z_]\w*)\s*\{')
    while i < n:
        m = pat.search(s, i)
        if not m:
            break
        depth = 1
        j = m.end()
        while j < n and depth > 0:
            if s[j] == '{':
                depth += 1
            elif s[j] == '}':
                depth -= 1
            j += 1
        if depth != 0:
            break
        body = s[m.end():j - 1]
        flat, blocks = [], []

        def walk(chunk, in_entry):
            k = 0
            while k < len(chunk):
                bm = pat.search(chunk, k)
                if not bm:
                    seg = chunk[k:]
                    if in_entry:
                        for stmt in seg.split(';'):
                            tok = stmt.strip().split()
                            if tok:
                                flat.append(tok[0])
                    return
                before = chunk[k:bm.start()]
                if in_entry:
                    for stmt in before.split(';'):
                        tok = stmt.strip().split()
                        if tok:
                            flat.append(tok[0])
                d2 = 1
                q = bm.end()
                while q < len(chunk) and d2 > 0:
                    if chunk[q] == '{':
                        d2 += 1
                    elif chunk[q] == '}':
                        d2 -= 1
                    q += 1
                blocks.append(bm.group(1))
                walk(chunk[bm.end():q - 1], False)
                k = q

        walk(body, True)
        entries[m.group(1)] = (flat, blocks)
        i = j
    return entries


# ---- validation ------------------------------------------------------------

def validate(kernel, schema, gui, emitted):
    errs = []
    f = kernel_facts(kernel['network'], kernel['transient'], kernel['point'])
    pdes = schema['PIPE_DEST']
    point_top = set(schema['STEADY_TOP_BLOCKS']) - {
        'fluid', 'nodes', 'pipes', 'sources', 'time', 'tracers'}

    # A/B: destinations exist in the kernel
    for field, d in sorted(pdes.items()):
        block, key = d['block'], d['key']
        if block is None:
            if key not in f['pipe_keys']:
                errs.append(
                    f"schema: flat field '{field}' -> pipe key '{key}' not "
                    f"read off pd.* in network.cpp")
            continue
        segs = block.split('.')
        first = segs[0]
        if first not in (f['network_blocks'] | f['transient_blocks']
                         | f['point_blocks']):
            errs.append(
                f"schema: field '{field}' -> block '{first}' is not opened "
                f"by the kernel")
            continue
        for seg in segs[1:]:
            if seg not in (f['network_blocks'] | f['transient_blocks']
                           | f['point_blocks']):
                errs.append(
                    f"schema: field '{field}' -> nested block '{seg}' in "
                    f"'{block}' is not opened by the kernel")
        if key == '<name>':
            continue
        pool = (f['point_keys'] if first in point_top
                else (f['network_keys'] | f['transient_keys']))
        if block.startswith('separators.'):
            pool = f['point_keys']
        if key not in pool:
            where = ('pointElementsApp.cpp' if pool is f['point_keys']
                     else 'network.cpp/transient.cpp')
            errs.append(
                f"schema: field '{field}' -> block '{block}' key '{key}' "
                f"not read in {where}")

    # top-level block lists
    for b in schema['STEADY_TOP_BLOCKS']:
        if b not in f['network_blocks'] | f['point_blocks']:
            errs.append(f"schema: steady top block '{b}' not opened by the kernel")
    for b in schema['TRANSIENT_TOP_BLOCKS']:
        if b not in f['transient_blocks'] | f['network_blocks']:
            errs.append(f"schema: transient top block '{b}' not opened by the kernel")

    # case-level sections
    all_keys = f['network_keys'] | f['transient_keys']
    for sec in ('NODE_DEST', 'SOURCE_DEST', 'FLUID_DEST', 'TIME_DEST'):
        for field, d in sorted(schema[sec].items()):
            if d['key'] not in all_keys:
                errs.append(
                    f"schema: {sec}.{field} -> key '{d['key']}' not read by "
                    f"the kernel")

    # C: coverage
    required = list(gui['ALL_DEVICE_FIELDS']) + EXTRA_MODEL_FIELDS
    for field in required:
        if field not in pdes:
            errs.append(f"coverage: GUI model field '{field}' has no schema entry")
    for field in pdes:
        if field not in required:
            errs.append(f"coverage: schema field '{field}' is not a GUI model field")

    # D: serializer output
    for item in emitted:
        name, text = item['name'], item['text']
        blocks = parse_case_blocks(text)
        for top in sorted(blocks):
            if top in schema.get('SERIALIZER_ONLY_TOP_BLOCKS', []):
                continue
            if top not in f['network_blocks'] | f['point_blocks'] | f['transient_blocks']:
                errs.append(f"emitted[{name}]: top block '{top}' not opened by the kernel")
        if 'pipes' not in blocks:
            continue
        for pipe, (flat, nested) in sorted(parse_pipe_entries(blocks['pipes']).items()):
            for k in flat:
                if k not in f['pipe_keys']:
                    errs.append(
                        f"emitted[{name}]: pipe '{pipe}' writes unknown flat "
                        f"key '{k}' (not read off pd.* in network.cpp)")
            for nb in nested:
                if nb not in f['network_blocks']:
                    errs.append(
                        f"emitted[{name}]: pipe '{pipe}' opens unknown block "
                        f"'{nb}'")
    return errs, f


NODE_PROBE = r"""
import { pathToFileURL } from 'node:url';
const dist = process.argv[2];
const E = await import(pathToFileURL(dist + '/editor.js').href);
const S = await import(pathToFileURL(dist + '/modelSchema.js').href);

function baseModel() {
  let m = E.emptyModel();
  const a = E.addNode(m, 0, 0, 'A');
  const b = E.addNode(a.model, 1, 0, 'B');
  let mm = E.setNodePressure(b.model, a.id, 5e6);
  mm = E.setNodePressure(mm, b.id, 2e6);
  mm = E.addPipe(mm, a.id, b.id);
  mm = E.addSource(mm, 'B', 1e-6);
  return mm;
}
function withPipe(patch, fluid) {
  let m = baseModel();
  if (fluid) m = { ...m, fluid: { ...m.fluid, ...fluid } };
  m = E.setPipeFields(m, m.pipes[0].id, patch);
  return m;
}

const emitted = [];
const plain = baseModel();
emitted.push({ name: 'plain.steady', text: E.networkToCaseText(plain) });
emitted.push({ name: 'plain.transient', text: E.modelToTransientCaseText(plain) });

for (const fam of E.E4_DEVICE_FAMILIES) {
  const patch = {};
  for (const k of fam.fields) patch[k] = fam.defaults[k];
  const m = withPipe(patch);
  emitted.push({ name: fam.id + '.steady', text: E.networkToCaseText(m) });
  emitted.push({ name: fam.id + '.transient', text: E.modelToTransientCaseText(m) });
}
const thermal = withPipe({
  correlation: 'beggsBrill', flowPattern: 0, flowPatternMap: 'taitelDukler',
  hbGriffith: 'false', flowIndex: 0.5, consistency: 1, yieldStress: 0.5,
  jouleThomson: 2e-6, wallHeatTransfer: 12, wallModel: 0,
  wallTemperature: 278, heatCapacity: 2100,
  insulInnerRadius: 0.05, insulThickness: [0.01], insulConductivity: [0.04],
  insulOuterFilm: 8,
  hxType: 'setpoint', hxCapacity: 1e5, hxTemperature: 320, hxPosition: 12,
}, { blackoil: { gasGravity: 0.65, oilDensity: 850, gor: 100,
  waterCut: 0.1, temperature: 300, surfaceTension: 0.02 } });
emitted.push({ name: 'thermal.steady', text: E.networkToCaseText(thermal) });
emitted.push({ name: 'thermal.transient', text: E.modelToTransientCaseText(thermal) });

console.log(JSON.stringify({
  schema: {
    PIPE_DEST: S.PIPE_DEST,
    NODE_DEST: S.NODE_DEST, SOURCE_DEST: S.SOURCE_DEST,
    FLUID_DEST: S.FLUID_DEST, TIME_DEST: S.TIME_DEST,
    STEADY_TOP_BLOCKS: S.STEADY_TOP_BLOCKS,
    TRANSIENT_TOP_BLOCKS: S.TRANSIENT_TOP_BLOCKS,
    SERIALIZER_ONLY_TOP_BLOCKS: S.SERIALIZER_ONLY_TOP_BLOCKS,
  },
  gui: {
    ALL_DEVICE_FIELDS: E.ALL_DEVICE_FIELDS,
    DEVICE_FIELDS: E.DEVICE_FIELDS,
    BASIC_DEVICE_FIELDS: E.BASIC_DEVICE_FIELDS,
  },
  emitted,
}));
"""


def run_probe(node, repo):
    import tempfile
    with tempfile.NamedTemporaryFile('w', suffix='.mjs', delete=False) as fh:
        fh.write(NODE_PROBE)
        script = fh.name
    try:
        p = subprocess.run([node, script, os.path.join(repo, 'gui', 'frontend', 'dist')],
                           capture_output=True, text=True)
        if p.returncode != 0:
            raise RuntimeError(p.stderr[-800:])
        return json.loads(p.stdout)
    finally:
        os.unlink(script)


def read(path):
    with open(path, encoding='utf-8') as fh:
        return fh.read()


def main():
    if len(sys.argv) != 3:
        raise SystemExit(__doc__)
    node, repo = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2])
    kernel = {
        'network': read(os.path.join(repo, 'src/1d/src/network.cpp')),
        'transient': read(os.path.join(repo, 'src/1d/src/transient.cpp')),
        'point': read(os.path.join(repo, 'src/1d/apps/pointElementsApp.cpp')),
    }
    probe = run_probe(node, repo)
    schema, gui, emitted = probe['schema'], probe['gui'], probe['emitted']

    checks, fails = 0, []

    def ok(name, cond, detail=""):
        nonlocal checks
        checks += 1
        print(('ok:   ' if cond else 'FAIL: ') + name + ('' if cond else ' | ' + str(detail)))
        if not cond:
            fails.append(name)

    errs, facts = validate(kernel, schema, gui, emitted)
    ok('baseline: schema agrees with kernel and serializer', not errs,
       '; '.join(errs[:4]))
    ok('kernel vocabularies are non-trivial',
       len(facts['pipe_keys']) > 50 and len(facts['network_blocks']) > 15,
       f"{len(facts['pipe_keys'])} pipe keys / {len(facts['network_blocks'])} blocks")

    n_flat = sum(1 for d in schema['PIPE_DEST'].values() if d['block'] is None)
    ok('schema maps flat pipe keys and nested blocks',
       n_flat > 30 and len(schema['PIPE_DEST']) - n_flat > 80,
       f'flat={n_flat} block={len(schema["PIPE_DEST"]) - n_flat}')
    ok('every emitted pipe entry is free of point-element flat keys',
       not any('jetNozzleArea' in item['text'] or 'sepFeedRate' in item['text']
               or 'chokeArea' in item['text'] for item in emitted
               if item['name'] != 'thermal.steady' and item['name'] != 'thermal.transient'))

    # E: mutations must be refused
    def expect(name, mut_kernel, mut_schema, mut_emitted, needle):
        k = dict(kernel)
        if mut_kernel:
            k.update(mut_kernel)
        s = json.loads(json.dumps(schema))
        if mut_schema:
            s = mut_schema(s)
        e = json.loads(json.dumps(emitted))
        if mut_emitted:
            e = mut_emitted(e)
        errs2, _ = validate(k, s, gui, e)
        ok(f'E: {name} is refused', any(needle in x for x in errs2), str(errs2[:2]))

    expect('renamed kernel flat key',
           {'network': kernel['network'].replace('"wallHeatTransfer"', '"wallHeatTransferX"')},
           None, None, "wallHeatTransfer")

    def drop_block(s):
        s['PIPE_DEST']['jetNozzleArea'] = {'block': 'jetPumpsOld', 'key': 'nozzleArea', 'kind': 'num'}
        return s
    expect('unknown destination block', None, drop_block, None, "jetPumpsOld")

    def bad_key(s):
        s['PIPE_DEST']['jetNozzleArea'] = {'block': 'jetPumps', 'key': 'nozzleAreaX', 'kind': 'num'}
        return s
    expect('unknown destination key', None, bad_key, None, "nozzleAreaX")

    def drop_coverage(s):
        del s['PIPE_DEST']['valve']
        return s
    expect('missing coverage of a GUI field', None, drop_coverage, None, "'valve'")

    def orphan(s):
        s['PIPE_DEST']['ghostField'] = {'block': None, 'key': 'valve', 'kind': 'num'}
        return s
    expect('orphan schema field', None, orphan, None, "'ghostField'")

    def inject_leak(e):
        for item in e:
            if item['name'] == 'plain.steady':
                item['text'] = item['text'].replace(
                    'elevation 0;', 'elevation 0; jetNozzleArea 1e-4;')
        return e
    expect('point-element flat leak in emitted pipes', None, None, inject_leak,
           "unknown flat key 'jetNozzleArea'")

    def inject_top(e):
        for item in e:
            if item['name'] == 'plain.steady':
                item['text'] += '\nmystery { a 1; }\n'
        return e
    expect('unknown emitted top-level block', None, None, inject_top, "mystery")

    def bad_section(s):
        s['TIME_DEST']['reportEvery'] = {'block': None, 'key': 'reportEach', 'kind': 'num'}
        return s
    expect('unknown section key', None, bad_section, None, "reportEach")

    print(f"\n{checks - len(fails)}/{checks} checks passed")
    if fails:
        print("FAILURES:")
        for x in fails:
            print("  -", x)
        return 1
    return 0


if __name__ == '__main__':
    sys.exit(main())
