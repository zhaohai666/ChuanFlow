/**
 * E6 tests — the six nested per-pipe property blocks (controllers / leak /
 * heatExchanger / insulation / survey / tracerInjection) plus the case-level
 * tracers{}.
 *
 * Four kinds of case:
 *   1. whitelist alignment — every spec's keys are re-derived from the kernel
 *      source text (network.cpp's own `k != "..."` refusal chains), so adding
 *      or renaming a kernel key without the panel turns the suite red.
 *   2. round-trip — render a form into dictionary text, parse it back with the
 *      GUI's own brace-aware splitter, every declared field survives with the
 *      right type, and the rest of the pipe entry (geometry, scalar lists,
 *      comments, the OTHER nested blocks) stays byte-for-byte intact.
 *   3. rejection — the mirrored kernel guard throws with an explicit message.
 *   4. advisories — dependency / mutex / engine-scope notes fire exactly when
 *      the kernel would refuse, and only as advisories (write-back allowed).
 */

import test from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { fileURLToPath } from 'node:url';
import path from 'node:path';
import {
  SUB_BLOCKS,
  SUB_BLOCK_NAMES,
  TRACERS_SPEC,
  renderSubBlockLines,
  applyPipeSubBlock,
  parsePipeSubBlock,
  pipeEntryFlatKv,
  pipeEntrySpan,
  splitEntryStatements,
  applyTracers,
  parseTracers,
  tracerNamesOf,
  subBlockAdvisories, fluidIsMarched,
} from '../frontend/dist/pipeSubBlocks.js';

const HERE = path.dirname(fileURLToPath(import.meta.url));
const REPO = path.resolve(HERE, '../..');
const NETWORK_CPP = readFileSync(path.join(REPO, 'src/1d/src/network.cpp'), 'utf8');

// ---------------------------------------------------------------------------
// Fixtures.
// ---------------------------------------------------------------------------

const CASE = `nodes
{
    A { p 30000; };
    B { p 20000; };
}
pipes
{
    P1 { from A; to B; length 100; diameter 0.1;   // horizontal, smooth
         roughness 4.6e-5; heatCapacity 2000;
         insulation { innerRadius 0.05; thickness (0.03 0.02);
                      conductivity (0.05 0.03); outerCoefficient 8; }
    }
}
`;

const entryText = (text) => pipeEntrySpan(text, 'P1').body;

/** 只改 P1 的一个子块，返回新算例文本。 */
const withBlock = (text, block, values, ctx) => applyPipeSubBlock(text, 'P1', block, values, ctx);

// ---------------------------------------------------------------------------
// 1. whitelist alignment with the kernel source.
// ---------------------------------------------------------------------------

/** 从 network.cpp 的 `k != "a" && k != "b"` 拒绝链里抓出键名。 */
function kernelKeys(refusalAnchor) {
  const at = NETWORK_CPP.indexOf(refusalAnchor);
  assert.ok(at >= 0, `kernel source lost the anchor '${refusalAnchor}'`);
  const window = NETWORK_CPP.slice(at, at + 4000);
  const chain = window.slice(0, window.indexOf('cfFatal'));
  const keys = [...chain.matchAll(/k\s*!=\s*"([^"]+)"/g)].map((m) => m[1]);
  assert.ok(keys.length > 0, `no key chain near '${refusalAnchor}'`);
  return keys;
}

test('E6-1 controllers 白名单与内核逐条一致', () => {
  const kernel = kernelKeys('if (k != "type" && k != "kp"');
  const gui = SUB_BLOCKS.controllers.keys;
  assert.deepEqual(new Set(gui), new Set(kernel),
    'controllers: GUI 字段表与 network.cpp 的 unknown-key 拒绝链不一致');
  assert.equal(gui.length, kernel.length, 'controllers: 键数漂移');
  // 面板字段必须覆盖全部白名单键（漏一个就是「内核有、界面没接线」）。
  const fielded = new Set(SUB_BLOCKS.controllers.fields.map((f) => f.key));
  assert.deepEqual([...kernel].filter((k) => !fielded.has(k)), [],
    'controllers: 内核可读键没有面板字段');
});

test('E6-2 leak / heatExchanger / insulation / survey 白名单一致', () => {
  assert.deepEqual(SUB_BLOCKS.leak.keys, kernelKeys('if (k != "on" && k != "diameter"'));
  assert.deepEqual(SUB_BLOCKS.heatExchanger.keys,
    kernelKeys('if (k != "label" && k != "type" && k != "capacity"'));
  assert.deepEqual(SUB_BLOCKS.survey.keys, kernelKeys('if (k != "md" && k != "inclination"'));
  // insulation 无 unknown-key 链（四个键直接 getScalar*），按读点核对。
  for (const k of ['innerRadius', 'thickness', 'conductivity', 'outerCoefficient']) {
    assert.match(NETWORK_CPP, new RegExp(`ins\\.get\\w+\\("${k}"`), `insulation.${k} 读点消失`);
    assert.ok(SUB_BLOCKS.insulation.fields.some((f) => f.key === k), `insulation.${k} 缺字段`);
  }
});

test('E6-3 类型/算子词表与内核枚举一致', () => {
  assert.match(NETWORK_CPP, /the family is pid, esd, psv, cascade, /,
    'controllers 类型枚举的第一行文案变动，词表需同步');
  assert.match(NETWORK_CPP, /asc, manual, table, std or linearcombination/,
    'controllers 类型枚举的末行文案变动，词表需同步');
  const f = SUB_BLOCKS.controllers.fields.find((x) => x.key === 'function');
  assert.deepEqual(f.options, ['add', 'sub', 'mul', 'div', 'pow', 'mod', 'gt', 'lt',
    'ge', 'le', 'eq', 'neq', 'sqrt', 'abs', 'exp', 'ln', 'log10', 'cos', 'sin',
    'tan', 'acos', 'asin', 'atan', 'sgn', 'ceil', 'floor']);
  const unit = SUB_BLOCKS.controllers.fields.find((x) => x.key === 'outputUnit');
  assert.deepEqual(unit.options, ['Sm3/s', 'Sm3/h', 'Sm3/d']);
});

// ---------------------------------------------------------------------------
// 2. round-trip + byte-exact preservation of everything else.
// ---------------------------------------------------------------------------

test('E6-4 controllers 写回/读回，兄弟语句逐字保留', () => {
  const values = { type: 'pid', kp: 1.5, ki: 0.2, setpoint: 1.5e5, mode: 1, delay: 3 };
  const next = withBlock(CASE, 'controllers', values);
  const back = parsePipeSubBlock(next, 'P1', 'controllers');
  // JS 数字 1.5e5 落进字典是十进制展开（内核两边解析同值），界面回读一致。
  assert.deepEqual(back, { type: 'pid', kp: '1.5', ki: '0.2', setpoint: '150000', mode: '1', delay: '3' });
  // 兄弟语句：注释、扁平键、嵌套 insulation（含 (..) 列表）都原样存在。
  assert.ok(next.includes('// horizontal, smooth'), '行内注释丢失');
  assert.ok(next.includes('heatCapacity 2000;'), '兄弟扁平键丢失');
  assert.ok(next.includes('roughness 4.6e-5;'), '兄弟几何键丢失');
  const stmt = (text, name) => splitEntryStatements(entryText(text)).find((x) => x.name === name).text;
  assert.equal(stmt(next, 'insulation'), stmt(CASE, 'insulation'), '嵌套块文本被改写');
  const ins = parsePipeSubBlock(next, 'P1', 'insulation');
  assert.deepEqual(ins.thickness, ['0.03', '0.02'], '嵌套 insulation 的标量列表被破坏');
  assert.deepEqual(ins.conductivity, ['0.05', '0.03']);
  // 语句顺序保持原样（不得把 kv 与 block 分堆重排）。
  assert.deepEqual(splitEntryStatements(entryText(next)).map((x) => x.name),
    ['from', 'to', 'length', 'diameter', 'roughness', 'heatCapacity', 'insulation', 'controllers']);
  // 二次写入同一块是替换而非追加。
  const again = applyPipeSubBlock(next, 'P1', 'controllers', { type: 'esd', setpoint: 2e5, mode: 1 });
  assert.equal((again.match(/controllers \{/g) || []).length, 1, 'controllers 块被重复追加');
  assert.deepEqual(parsePipeSubBlock(again, 'P1', 'controllers'), { type: 'esd', setpoint: '200000', mode: '1' });
  assert.ok(again.includes('insulation { innerRadius 0.05'), '改 controllers 时 insulation 丢了');
});

test('E6-5 清除子块只删本块', () => {
  const withBoth = applyPipeSubBlock(
    withBlock(CASE, 'leak', { on: 1, diameter: 0.02, Cd: 0.62 }),
    'P1', 'survey', { md: [0, 50, 100], inclination: [0, 30, 30] },
    { length: 100 },
  );
  assert.ok(withBoth.includes('leak {') && withBoth.includes('survey {'));
  const removed = applyPipeSubBlock(withBoth, 'P1', 'leak', null);
  assert.ok(!removed.includes('leak {'), 'leak 未删除');
  assert.ok(removed.includes('survey {'), '删 leak 连带删了 survey');
  assert.ok(removed.includes('insulation { innerRadius 0.05'), '删 leak 连带删了 insulation');
  assert.deepEqual(parsePipeSubBlock(removed, 'P1', 'survey').md, ['0', '50', '100']);
});

test('E6-5b 删除 leak 不得吃掉同名扁平键 diameter', () => {
  // leak{diameter} 与管段扁平键 diameter 是两条不同的声明（内核分别经
  // ld.getScalarOr("diameter") 与 pd.getScalar("diameter") 读取），
  // 清块时若按键名清理就会把管径改掉。
  const t = withBlock(CASE, 'leak', { on: 1, diameter: 0.02, Cd: 0.62 });
  assert.ok(pipeEntryFlatKv(t, 'P1').diameter === '0.1', '扁平 diameter 在写入时已丢失');
  const removed = applyPipeSubBlock(t, 'P1', 'leak', null);
  assert.equal(pipeEntryFlatKv(removed, 'P1').diameter, '0.1', '删 leak 把管径删了');
  assert.ok(!removed.includes('leak {'));
});

test('E6-6 列表字段渲染为 (a b c) 且可读回数组', () => {
  const next = withBlock(CASE, 'insulation',
    { innerRadius: 0.05, thickness: '0.03 0.02', conductivity: [0.05, 0.03], outerCoefficient: 8 });
  assert.ok(next.includes('thickness (0.03 0.02);'), next);
  assert.ok(next.includes('conductivity (0.05 0.03);'), next);
  const back = parsePipeSubBlock(next, 'P1', 'insulation');
  assert.deepEqual(back.thickness, ['0.03', '0.02']);
  assert.deepEqual(back.conductivity, ['0.05', '0.03']);
  assert.equal(back.outerCoefficient, '8');
});

test('E6-7 bool 开关统一渲染为 1/0', () => {
  const onCases = [['1', '1'], ['true', '1'], ['on', '1'], ['yes', '1']];
  const offCases = [['0', '0'], ['false', '0'], ['off', '0'], ['no', '0']];
  for (const [raw, want] of onCases) {
    const t = withBlock(CASE, 'leak', { on: raw, diameter: 0.01 });
    assert.ok(new RegExp(`leak \\{ on ${want};`).test(t), `${raw} -> ${want} 渲染错：${t}`);
  }
  for (const [raw, want] of offCases) {
    const t = withBlock(CASE, 'leak', { on: raw });
    assert.ok(new RegExp(`leak \\{ on ${want};`).test(t), `${raw} -> ${want} 渲染错：${t}`);
  }
  assert.throws(() => withBlock(CASE, 'leak', { on: 'maybe', diameter: 0.01 }), /既不是数字也不是合法开关词/);
  // 「非零即开」：0.6 与 1 对内核等价，且数字原样保留不被改写。
  const sixty = withBlock(CASE, 'leak', { on: 0.6, diameter: 0.01 });
  assert.ok(sixty.includes('leak { on 0.6;'), sixty);
  assert.throws(() => withBlock(CASE, 'leak', { on: 'off', diameter: 0.01 }), /不得声明 diameter/);
});

// ---------------------------------------------------------------------------
// 3. rejection — 镜像的内核守卫。
// ---------------------------------------------------------------------------

const reject = (block, values, frag, ctx = {}) => {
  assert.throws(() => renderSubBlockLines(block, values, ctx), (e) => {
    assert.ok(e.message.includes(frag), `${block}: 期望含「${frag}」，实得「${e.message}」`);
    return true;
  });
};

test('E6-8 controllers 的 MODE / 增益 / 每类必填守卫', () => {
  reject('controllers', { type: 'pid', kp: 1, mode: 2.5 }, '整数 1..5');
  reject('controllers', { type: 'pid', kp: 1, mode: 6 }, 'outside 1..5');
  reject('controllers', { type: 'pid', kp: -1 }, '不可为负');
  reject('controllers', { type: 'pid' }, '没有任何正增益');
  reject('controllers', { type: 'psv', kp: 1 }, 'psv 需要正的 setpoint');
  reject('controllers', { type: 'switch', kp: 1 }, 'switch 必须声明 setpoint');
  reject('controllers', { type: 'scaler', kp: 1 }, 'scaler 必须声明 lowLimit 与 highLimit');
  reject('controllers', { type: 'scaler', lowLimit: 5, highLimit: 5 }, 'highLimit 必须高于 lowLimit');
  reject('controllers', { type: 'cascade', kp: 1 }, 'cascade 必须声明 secondary');
  reject('controllers', { type: 'selector', kp: 1 }, 'highFrom 与 lowFrom');
  reject('controllers', { type: 'override', highFrom: 'A' }, 'highFrom 与 lowFrom');
  reject('controllers', { type: 'manual', kp: 1 }, 'manualOutput');
  reject('controllers', { type: 'asc', setpoint: 1 }, '没有任何正放大');
  reject('controllers', { type: 'asc', amp1: -1 }, '不可为负');
  reject('controllers', { type: 'std', kp: 1 }, 'rhoSurface');
  reject('controllers', { type: 'std', rhoSurface: 1.2, kp: 1, measure: 'pressure' }, '不能是 pressure');
  reject('controllers', { type: 'algebraic' }, '必须声明 function');
  reject('controllers', { type: 'algebraic', function: 'log' }, '不在算子表内');
  reject('controllers', { type: 'linearcombination', kp: 1 }, 'coefficients');
  reject('controllers', { type: 'linearcombination', coefficients: [1, 2, 3, 4] }, '只接三个输入');
  reject('controllers', { type: 'table', tableX: [0, 1], tableY: [0] }, '至少 2 个节点');
  reject('controllers', { type: 'table', tableX: [0, 1, 2], tableY: [0, 1] }, '长度不等');
  reject('controllers', { type: 'table', tableX: [0, 0, 1], tableY: [0, 1, 1] }, '不严格递增');
  reject('controllers', { type: 'esd', setpoint: 1, delay: -1 }, 'delay 不可为负');
  reject('controllers', { type: 'esd', setpoint: 1, pmcas: 0 }, 'at least one sample');
  reject('controllers', { type: 'esd', setpoint: 1, openMode: 'middle' }, 'above/below');
  reject('controllers', { type: 'esd', setpoint: 1, maxSignal: 0, minSignal: 1 }, 'maxSignal 必须高于');
  reject('controllers', { type: 'esd', setpoint: 1, openingTime: 0 }, 'travel time 必须为正');
  reject('controllers', { type: 'weird' }, 'the family is pid');
  assert.doesNotThrow(() => renderSubBlockLines('controllers',
    { type: 'esd', setpoint: 1.5e5, mode: 1, delay: 0 }));
});

test('E6-9 leak 的开关与孔板守卫', () => {
  reject('leak', { on: 0, diameter: 0.02 }, '不得声明 diameter / Cd');
  reject('leak', { on: 1 }, 'diameter 不为正');
  reject('leak', { on: 1, diameter: 0.02, Cd: 1.2 }, 'Cd 必须在 (0,1]');
  reject('leak', { on: 1, diameter: 0.02, Cd: 0 }, 'Cd 必须在 (0,1]');
  reject('leak', { on: 1, diameter: 0.02, bore: 0.01 }, 'unknown key');
  assert.doesNotThrow(() => renderSubBlockLines('leak', { on: 0 }));
  assert.doesNotThrow(() => renderSubBlockLines('leak', { on: 1, diameter: 0.02, Cd: 0.6 }));
});

test('E6-10 heatExchanger 的类型 / 负荷 / 位置守卫', () => {
  reject('heatExchanger', { type: 'controlled', capacity: 0 }, 'capacity 为 0');
  reject('heatExchanger', { type: 'setpoint' }, '没有温度');
  reject('heatExchanger', { type: 'other' }, 'setpoint 或 controlled');
  // time 在内核白名单里（所以能进到 check），但稳态没有时间轴 -> 专用拒绝。
  reject('heatExchanger', { temperature: 60, time: '0 1' }, '没有时间轴');
  reject('heatExchanger', { temperature: 60, duty: 1e5 }, 'unknown key');
  reject('heatExchanger', { temperature: 60, absPosition: 120 }, '落在管外', { length: 100 });
  reject('heatExchanger', { temperature: 60, position: 1.5 }, '落在管外', { length: 100 });
  reject('heatExchanger', { temperature: 60, position: 0.5 },
    '需要管段先声明 length');
  assert.doesNotThrow(() => renderSubBlockLines('heatExchanger',
    { type: 'setpoint', temperature: 60, position: 0.5 }, { length: 100 }));
  assert.doesNotThrow(() => renderSubBlockLines('heatExchanger',
    { type: 'controlled', capacity: 5e5, absPosition: 40 }, { length: 100 }));
});

test('E6-11 insulation 的层栈守卫', () => {
  reject('insulation', { innerRadius: 0, thickness: [0.03], conductivity: [0.05] }, 'innerRadius');
  reject('insulation', { innerRadius: 0.05, thickness: [0.03, 0.02], conductivity: [0.05] },
    '每个厚度需要一个导热系数');
  reject('insulation', { innerRadius: 0.05, thickness: [0.03, 0], conductivity: [0.05, 0.03] },
    'thickness 必须为正');
  reject('insulation', { innerRadius: 0.05, thickness: [0.03], conductivity: [-0.05] },
    'conductivity 必须为正');
  reject('insulation', { innerRadius: 0.05, thickness: [0.03], conductivity: [0.05],
    outerCoefficient: -1 }, 'outerCoefficient 不可为负');
  assert.doesNotThrow(() => renderSubBlockLines('insulation',
    { innerRadius: 0.05, thickness: [0.03], conductivity: [0.05] }));
});

test('E6-12 survey 的测站守卫（含与管长的一致性）', () => {
  const ctx = { length: 100 };
  reject('survey', { md: [0], inclination: [0] }, '至少需要两个测站', ctx);
  reject('survey', { md: [0, 50, 100], inclination: [0, 30] }, '每个测站一个角度', ctx);
  reject('survey', { md: [5, 100], inclination: [0, 0] }, '必须从 0 开始', ctx);
  reject('survey', { md: [0, 120], inclination: [0, 0] }, '管长是 100', ctx);
  // 内核顺序：端点必须等于管长先于单调性被检查，所以要造一个「末站=管长但
  // 中间回退」的测斜才能打到 md 不单调那条守卫。
  reject('survey', { md: [0, 60, 50, 100], inclination: [0, 0, 0, 0] }, '不单调', ctx);
  reject('survey', { md: [0, 60, 120], inclination: [0, 0, 0] }, '管长是 100', ctx);
  reject('survey', { md: [0, 100], inclination: [0, 120] }, '超出 [−90, 90]', ctx);
  reject('survey', { md: [0, 100], inclination: [0, 0], azimuth: [0, 0] }, 'unknown key', ctx);
  assert.doesNotThrow(() => renderSubBlockLines('survey',
    { md: [0, 50, 100], inclination: [0, 30, 30] }, ctx));
});

test('E6-13 tracerInjection 依赖算例级 tracers 集合', () => {
  const names = ['T1', 'T2'];
  reject('tracerInjection', { T1: 1 }, '需要先声明算例级 tracers', { tracerNames: [] });
  reject('tracerInjection', { T3: 1 }, "不在算例 tracers{} 集合里", { tracerNames: names });
  reject('tracerInjection', { T1: -1 }, '浓度为负', { tracerNames: names });
  reject('tracerInjection', {}, '至少要给一个物种声明浓度', { tracerNames: names });
  assert.deepEqual(renderSubBlockLines('tracerInjection', { T1: 2, T2: 0.5 },
    { tracerNames: names }), ['T1 2;', 'T2 0.5;']);
});

test('E6-14 空块与未知块被拒', () => {
  assert.throws(() => renderSubBlockLines('leak', {}));
  assert.throws(() => renderSubBlockLines('nope', { a: 1 }), /unknown block/);
  assert.throws(() => applyPipeSubBlock(CASE, 'PX', 'leak', { on: 1 }), /找不到管段/);
});

test('E6-15 tracers 的 count/names 守卫与整块替换', () => {
  assert.throws(() => applyTracers(CASE, { count: -1, names: [] }), /有符号量/);
  assert.throws(() => applyTracers(CASE, { count: 2, names: ['T1'] }), /每个物种一个名字/);
  assert.throws(() => applyTracers(CASE, { count: 0, names: ['T1'] }), /名字没人读/);
  assert.throws(() => applyTracers(CASE, { count: 1, names: ['1T'] }), /必须是裸词/);
  // 内核顺序：count/names 数量不符先于词形被拒（前端把两条都覆盖）。
  assert.throws(() => applyTracers(CASE, { count: 2, names: ['1T'] }), /每个物种一个名字/);
  const t = applyTracers(CASE, { count: 2, names: ['T1', 'T2'] });
  assert.deepEqual(parseTracers(t), { count: 2, names: ['T1', 'T2'] });
  assert.deepEqual(tracerNamesOf(t), ['T1', 'T2']);
  // 再写一次是替换，不是追加第二个 tracers{}。
  const t2 = applyTracers(t, { count: 3, names: ['T1', 'T2', 'T3'] });
  assert.equal((t2.match(/tracers/g) || []).length, 1, t2);
  assert.deepEqual(parseTracers(t2).names, ['T1', 'T2', 'T3']);
  // 移除后回到未声明路径。
  const t3 = applyTracers(t2, null);
  assert.equal(parseTracers(t3), null);
  assert.ok(t3.includes('P1 { from A; to B; length 100;'), '删 tracers 动了管段');
  // 未声明时写入到文末。
  const bare = applyTracers('nodes\n{\n    A { p 1; }\n}\n', { count: 1, names: ['X'] });
  assert.deepEqual(parseTracers(bare).names, ['X']);
});

// ---------------------------------------------------------------------------
// 4. advisories.
// ---------------------------------------------------------------------------

test('E6-19 insulation 缺壁温基准时给出内核 fatal 级提示（5485-5497）', () => {
  // 基准算例声明了 insulation 但没有 wallTemperature：层栈算出 wallHeatTransfer
  // 后，稳态温度推进走「有壁面换热」分支，内核 5485 要求壁温基准。
  const adv = subBlockAdvisories(CASE, 'P1');
  assert.ok(adv.some((a) => a.block === 'insulation' && a.level === 'warn'
    && a.msg.includes('wallTemperature')), JSON.stringify(adv));
  // 扁平键 wallTemperature 到位即闭嘴（提示不阻断写回，内核该分支已被满足）。
  const withWall = CASE.replace('heatCapacity 2000;', 'heatCapacity 2000; wallTemperature 300;');
  const adv2 = subBlockAdvisories(withWall, 'P1');
  assert.ok(!adv2.some((a) => a.block === 'insulation' && a.msg.includes('wallTemperature')),
    JSON.stringify(adv2));
  // geothermal 分支要的是 surfaceTemperature，给对它也不该报。
  const geo = CASE.replace('heatCapacity 2000;',
    'heatCapacity 2000; wallModel geothermal; surfaceTemperature 290;');
  const adv3 = subBlockAdvisories(geo, 'P1');
  assert.ok(!adv3.some((a) => a.block === 'insulation' && a.msg.includes('wallTemperature')),
    JSON.stringify(adv3));
  // geothermal 但只给了 wallTemperature —— 内核 5496 会 fatal，提示应仍在。
  const wrong = CASE.replace('heatCapacity 2000;', 'heatCapacity 2000; wallModel geothermal; wallTemperature 300;');
  const adv4 = subBlockAdvisories(wrong, 'P1');
  assert.ok(adv4.some((a) => a.block === 'insulation' && a.level === 'warn'), JSON.stringify(adv4));
});

test('E6-20 常物性网络上的热块提示换填充（内核 5423 fatal）', () => {
  assert.equal(fluidIsMarched(CASE), false, '基准算例应是常物性');
  const adv = subBlockAdvisories(CASE, 'P1');
  assert.equal(adv.filter((a) => a.block === 'insulation' && a.msg.includes('blackoil')).length, 1,
    JSON.stringify(adv));
  assert.ok(adv.some((a) => a.block === 'insulation' && a.msg.includes('wallTemperature')),
    JSON.stringify(adv));
  // fluid 段带 pvt 填充后，换填充提示应消失，壁温依赖提示保留。
  const marched = CASE.replace('nodes',
    'fluid\n{\n    pvt { pressure ( 1e6 2e6 ); rho ( 100 100 ); }\n}\nnodes\n{');
  assert.equal(fluidIsMarched(marched), true);
  const adv2 = subBlockAdvisories(marched, 'P1');
  assert.ok(!adv2.some((a) => a.msg.includes('blackoil')), JSON.stringify(adv2));
  assert.ok(adv2.some((a) => a.block === 'insulation' && a.msg.includes('wallTemperature')),
    JSON.stringify(adv2));
});

test('E6-16 依赖/互斥提示与内核 fatal 条件一致', () => {
  const hxNoCapacity = withBlock(
    CASE.replace('heatCapacity 2000;', 'airReference 1.0;'), 'heatExchanger',
    { type: 'setpoint', temperature: 60 },
  );
  const adv = subBlockAdvisories(hxNoCapacity, 'P1');
  assert.ok(adv.some((a) => a.block === 'heatExchanger' && a.level === 'warn'
    && a.msg.includes('heatCapacity')), JSON.stringify(adv));
  // heatCapacity 正时该条依赖提示消失（常物性换填充提示是另一条，见 E6-20）。
  assert.equal(subBlockAdvisories(withBlock(CASE, 'heatExchanger',
    { type: 'setpoint', temperature: 60 }), 'P1')
    .filter((a) => a.block === 'heatExchanger' && a.level === 'warn'
      && a.msg.includes('heatCapacity')).length, 0);

  const insConflict = withBlock(CASE, 'insulation',
    { innerRadius: 0.05, thickness: [0.03], conductivity: [0.05] });
  const withWall = insConflict.replace('roughness 4.6e-5;', 'roughness 4.6e-5; wallHeatTransfer 3;');
  assert.ok(subBlockAdvisories(withWall, 'P1').some((a) => a.block === 'insulation'
    && a.msg.includes('互斥')));

  const survConflict = withBlock(CASE, 'survey',
    { md: [0, 100], inclination: [0, 30] }, { length: 100 });
  const withSlug = survConflict.replace('roughness 4.6e-5;',
    'roughness 4.6e-5; slugPrediction { x 10; inclination 30; }');
  assert.ok(subBlockAdvisories(withSlug, 'P1').some((a) => a.block === 'survey'
    && a.msg.includes('slugPrediction')), JSON.stringify(subBlockAdvisories(withSlug, 'P1')));

  // 面板本身会在写回前拒掉这种组合，所以用「手写字典」文本验证提示层。
  const tiNoTracers = 'pipes\n{\n    P1 { from A; to B; length 100; diameter 0.1;\n           tracerInjection { T1 1; } }\n}\n';
  const advTi = subBlockAdvisories(tiNoTracers, 'P1');
  assert.ok(advTi.some((a) => a.block === 'tracerInjection'
    && a.level === 'warn' && a.msg.includes('没有 tracers')), JSON.stringify(advTi));
  const tiWrongName = 'tracers { count 1; names (T2); }\n'
    + 'pipes\n{\n    P1 { from A; to B; length 100; tracerInjection { T1 1; } }\n}\n';
  const advT2 = subBlockAdvisories(tiWrongName, 'P1');
  assert.ok(advT2.some((a) => a.block === 'tracerInjection' && a.msg.includes("不在 tracers names")), JSON.stringify(advT2));

  // 档位差异类提示：controllers（稳态忽略语义）与 heatExchanger（瞬态 fatal）。
  const advC = subBlockAdvisories(withBlock(CASE, 'controllers',
    { type: 'pid', kp: 1 }), 'P1');
  assert.ok(advC.some((a) => a.block === 'controllers' && a.level === 'info'
    && a.msg.includes('稳态求解器忽略')));
});

test('E6-17 子块的存在性判定与扁平键读取互不干扰', () => {
  const flat = pipeEntryFlatKv(CASE, 'P1');
  assert.equal(flat.length, '100');
  assert.equal(flat.heatCapacity, '2000');
  assert.equal(flat.insulation, undefined, '嵌套块不得当成扁平键暴露');
  assert.equal(parsePipeSubBlock(CASE, 'P1', 'controllers'), null);
  assert.equal(parsePipeSubBlock(CASE, 'PX', 'leak'), null);
  const st = splitEntryStatements(entryText(CASE));
  assert.ok(st.some((s) => s.kind === 'block' && s.name === 'insulation'));
  assert.ok(st.some((s) => s.kind === 'kv' && s.name === 'length'));
});

test('E6-18 六个块都能落到同一份算例且解析互不破坏', () => {
  let t = CASE;
  t = applyTracers(t, { count: 2, names: ['T1', 'T2'] });
  t = withBlock(t, 'controllers', { type: 'pid', kp: 2, setpoint: 1e5 });
  t = withBlock(t, 'leak', { on: 1, diameter: 0.02, Cd: 0.62 });
  t = withBlock(t, 'heatExchanger', { type: 'controlled', capacity: 4e5, absPosition: 60 }, { length: 100 });
  t = withBlock(t, 'insulation', { innerRadius: 0.05, thickness: [0.03, 0.02], conductivity: [0.05, 0.03], outerCoefficient: 8 });
  t = withBlock(t, 'survey', { md: [0, 50, 100], inclination: [0, 30, 30] }, { length: 100 });
  t = withBlock(t, 'tracerInjection', { T1: 1.0, T2: 0.25 }, { tracerNames: ['T1', 'T2'] });
  for (const name of SUB_BLOCK_NAMES) {
    const back = parsePipeSubBlock(t, 'P1', name);
    assert.ok(back, `${name} 读不回来`);
    // 再渲染一次必须逐字相同（幂等：面板重开不漂移）。
    const ctx = name === 'survey' ? { length: 100 }
      : name === 'tracerInjection' ? { tracerNames: ['T1', 'T2'] } : {};
    const lines = renderSubBlockLines(name, back, ctx);
    const re = applyPipeSubBlock(t, 'P1', name, back, ctx);
    assert.equal((re.match(new RegExp(`${name} \\{`, 'g')) || []).length, 1, `${name} 重复`);
    assert.deepEqual(parsePipeSubBlock(re, 'P1', name), back, `${name} 二次写回漂移`);
    assert.ok(lines.length > 0);
  }
  assert.equal(tracerNamesOf(t).length, 2);
});
