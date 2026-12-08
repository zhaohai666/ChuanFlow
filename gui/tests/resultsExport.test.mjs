/**
 * node --test 覆盖结果导出面（resultsExport.js）：
 *   1. RFC4180 转义 —— 引号 / 逗号 / 换行字段，纯文本直通；
 *   2. 单位换算数值 —— CSV/JSON 的显示值逐位对照 units.js 的 toDisplay，
 *      表头带 unitLabel；数字永不加千分位分组；
 *   3. JSON 文档 schema —— kind/version/meta（算例名、时间戳、单位制、
 *      内核版本）+ 列描述 + 行数组，NaN/缺失 -> null；
 *   4. Markdown 报告 —— 拓扑摘要、节点/管段表、极值行、未求解诚实标注；
 *   5. 空表 / NaN 行边界。
 * 纯函数层，无 DOM、无 Tauri；downloadText 只断言非浏览器环境抛错。
 */

import test from 'node:test';
import assert from 'node:assert/strict';
import {
  csvEscape,
  tableToCsv,
  tableToJson,
  transientTable,
  resultsCsv,
  resultsJson,
  extremeRows,
  buildReport,
  downloadText,
  STEADY_NODE_COLUMNS,
  STEADY_PIPE_COLUMNS,
} from '../frontend/dist/resultsExport.js';
import { UNIT_SYSTEMS, toDisplay, unitLabel } from '../frontend/dist/units.js';

const PSI = 6894.757293168361; // units.js 的 pressure 换算常数

// ---------------------------------------------------------------------------
// 1. RFC4180 escaping
// ---------------------------------------------------------------------------

test('csvEscape: 引号加倍并整体加引号，逗号/换行字段加引号，纯文本直通', () => {
  assert.equal(csvEscape('plain'), 'plain');
  assert.equal(csvEscape('a,b'), '"a,b"');
  assert.equal(csvEscape('say "hi"'), '"say ""hi"""');
  assert.equal(csvEscape('line1\nline2'), '"line1\nline2"');
  assert.equal(csvEscape('cr\r\nlf'), '"cr\r\nlf"');
  assert.equal(csvEscape(null), '');
  assert.equal(csvEscape(undefined), '');
  assert.equal(csvEscape(42), '42');
});

test('tableToCsv: 含特殊字符的表头与单元格逐字段转义', () => {
  const columns = [
    { key: 'name', label: '管段, "A"' },
    { key: 'note', label: '备注' },
  ];
  const rows = [{ name: 'P,1', note: 'x"y' }];
  const csv = tableToCsv(columns, rows, { unitSystem: UNIT_SYSTEMS.SI });
  assert.equal(csv, '"管段, ""A""",备注\n"P,1","x""y"\n');
});

// ---------------------------------------------------------------------------
// 2. unit conversion + formatting
// ---------------------------------------------------------------------------

test('tableToCsv: 表头带单位制标签，数值逐位对照 units.js toDisplay', () => {
  const columns = [{ key: 'p', label: '压力 p', family: 'pressure' }];
  const rows = [{ p: 2 * PSI }];
  const csv = tableToCsv(columns, rows, { unitSystem: UNIT_SYSTEMS.OILFIELD });
  const lines = csv.trim().split('\n');
  assert.equal(lines[0], `压力 p [${unitLabel('pressure', 'oilfield')}]`);
  const expected = String(Number(toDisplay(2 * PSI, 'pressure', 'oilfield').toPrecision(10)));
  assert.equal(lines[1], expected);
  assert.equal(lines[1], '2'); // 2 psi 精确落在整数上
});

test('tableToCsv: 数字无千分位分组，SI 直通', () => {
  const columns = [{ key: 'q', label: '流量 Q', family: 'rate' }];
  const csv = tableToCsv(columns, [{ q: 1234567.891 }], { unitSystem: UNIT_SYSTEMS.SI });
  assert.equal(csv.trim().split('\n')[1], '1234567.891');
});

test('tableToCsv: NaN / null / 空行边界', () => {
  const columns = [
    { key: 'name', label: '节点' },
    { key: 'p', label: '压力 p', family: 'pressure' },
  ];
  const csv = tableToCsv(columns, [{ name: 'A', p: NaN }, { name: 'B', p: null }],
    { unitSystem: UNIT_SYSTEMS.SI });
  assert.equal(csv, '节点,压力 p [Pa]\nA,\nB,\n');
  // 空行数组 -> 只剩表头；空列 -> 空文本
  assert.equal(tableToCsv(columns, [], { unitSystem: UNIT_SYSTEMS.SI }), '节点,压力 p [Pa]\n');
  assert.equal(tableToCsv([], [{ x: 1 }], {}), '');
});

// ---------------------------------------------------------------------------
// 3. JSON document
// ---------------------------------------------------------------------------

test('tableToJson: 元数据 + 列描述 + 行数组，NaN -> null', () => {
  const doc = tableToJson(STEADY_NODE_COLUMNS,
    [{ name: 'A', p: PSI }, { name: 'B', p: NaN }],
    { caseName: '算例1', unitSystem: UNIT_SYSTEMS.OILFIELD, kernelVersion: 'dev' });
  assert.equal(doc.kind, 'chuanflow-results-table');
  assert.equal(doc.version, 1);
  assert.equal(doc.meta.caseName, '算例1');
  assert.equal(doc.meta.kernelVersion, 'dev');
  assert.equal(doc.meta.unitSystem, UNIT_SYSTEMS.OILFIELD);
  assert.match(doc.meta.exportedAt, /^\d{4}-\d{2}-\d{2}T/);
  assert.deepEqual(doc.columns.map((c) => c.key), ['name', 'p']);
  assert.equal(doc.columns[1].unit, 'psi');
  assert.equal(doc.rows.length, 2);
  assert.equal(doc.rows[0].p, toDisplay(PSI, 'pressure', 'oilfield'));
  assert.equal(doc.rows[1].p, null);
});

test('resultsJson: 整文档 schema（steady 摘要 + 各表），无结果 -> null', () => {
  const steady = {
    nodes: [{ name: 'A', p: 3e4 }],
    pipes: [{ name: 'P1', q: 1e-3, v: 1.5, re: 4000, dp: 2e4,
      holdup: 0.9, regime: 'STRATIFIED', regimeOutlet: null, temperature: null }],
    iterations: 7, residual: 1e-8, converged: true,
  };
  const text = resultsJson({ caseName: 'c1', unitSystem: UNIT_SYSTEMS.SI, steady });
  const doc = JSON.parse(text);
  assert.equal(doc.kind, 'chuanflow-results');
  assert.equal(doc.meta.caseName, 'c1');
  assert.equal(doc.steady.converged, true);
  assert.equal(doc.steady.iterations, 7);
  assert.deepEqual(Object.keys(doc.tables).sort(), ['steadyNodes', 'steadyPipes']);
  assert.equal(doc.tables.steadyPipes.rows[0].regime, 'STRATIFIED');
  // 缺失的可选读数保持 null，不伪装成 0
  assert.equal(doc.tables.steadyPipes.rows[0].regimeOutlet, null);
  assert.equal(doc.tables.steadyPipes.rows[0].temperature, null);
  assert.equal(resultsJson({}), null);
});

// ---------------------------------------------------------------------------
// 4. transient table + CSV sections
// ---------------------------------------------------------------------------

test('transientTable: 宽表列 = t + 节点压力 + 管段流量，缺值 -> 空', () => {
  const transient = {
    nodeNames: ['A', 'B'],
    pipeNames: ['P1'],
    dt: 0.1, endTime: 0.2, steps: 2,
    samples: [
      { t: 0.1, pressure: { A: 100 }, flow: { P1: 1 }, alpha: {}, hydrate: {} },
      { t: 0.2, pressure: { B: 200 }, flow: {}, alpha: {}, hydrate: {} },
    ],
  };
  const { columns, rows } = transientTable(transient);
  assert.deepEqual(columns.map((c) => c.key), ['t', 'node:A', 'node:B', 'pipe:P1']);
  assert.equal(rows.length, 2);
  assert.equal(rows[0]['node:B'], null);
  assert.equal(rows[1]['pipe:P1'], null);
  const csv = tableToCsv(columns, rows, { unitSystem: UNIT_SYSTEMS.SI });
  const lines = csv.trim().split('\n');
  assert.equal(lines[0], '时间 t [s],节点 A 压力 [Pa],节点 B 压力 [Pa],管段 P1 流量 [m³/s]');
  assert.equal(lines[1], '0.1,100,,1');
  assert.equal(lines[2], '0.2,,200,');
});

test('resultsCsv: 稳态节点表 + 管段表 + 瞬态表分节（空行分隔），无结果 -> 空', () => {
  const csv = resultsCsv({
    steady: { nodes: [{ name: 'A', p: 1 }], pipes: [{ name: 'P1', q: 2, v: 3, re: 4, dp: 5 }] },
    transient: { nodeNames: ['A'], pipeNames: [], samples: [{ t: 0, pressure: { A: 9 }, flow: {} }] },
    unitSystem: UNIT_SYSTEMS.SI,
  });
  const sections = csv.split('\n\n');
  assert.equal(sections.length, 3);
  assert.match(sections[0], /^节点,压力 p \[Pa\]/);
  assert.match(sections[1], /^管段,流量 Q \[m³\/s\]/);
  assert.match(sections[2], /^时间 t \[s\],节点 A 压力 \[Pa\]/);
  assert.equal(resultsCsv({}), '');
});

// ---------------------------------------------------------------------------
// 5. Markdown report + extremes
// ---------------------------------------------------------------------------

const REPORT_MODEL = {
  nodes: [{ id: 1, name: 'A' }, { id: 2, name: 'B' }],
  pipes: [{ id: 3, name: 'P1', from: 'A', to: 'B' }],
  sources: [{ name: 'S1', node: 'A', rate: 1e-6 }],
};
const REPORT_STEADY = {
  nodes: [{ name: 'A', p: 3e4 }, { name: 'B', p: 1e4 }],
  pipes: [{ name: 'P1', q: 1e-3, v: 1, re: 4000, dp: 2e4,
    holdup: null, regime: 'DISPERSED_BUBBLE', regimeOutlet: null, temperature: 300 }],
  iterations: 5, residual: 1e-9, converged: true,
};

test('buildReport: 元数据、拓扑摘要、节点/管段表与极值行', () => {
  const md = buildReport({
    caseName: '算例X', unitSystem: UNIT_SYSTEMS.SI, kernelVersion: 'v1.2',
    model: REPORT_MODEL, steady: REPORT_STEADY,
    transient: { nodeNames: ['A'], pipeNames: ['P1'], dt: 0.1, endTime: 1, steps: 10,
      samples: [
        { t: 0.5, pressure: { A: 4e4 }, flow: { P1: 2e-3 } },
        { t: 1, pressure: { A: 5e3 }, flow: { P1: 5e-4 } },
      ] },
  });
  assert.match(md, /^# ChuanFlow 结果报告/);
  assert.match(md, /- 算例：算例X/);
  assert.match(md, /- 内核版本：v1\.2/);
  assert.match(md, /- 单位制：国际单位 SI/);
  assert.match(md, /节点 2 · 管段 1 · 源\/汇 1/);
  assert.match(md, /- P1：A → B/);
  // 表格：表头 + 分隔行 + 数据行
  assert.match(md, /\| 节点 \| 压力 p \[Pa\] \|/);
  assert.match(md, /\| A \| 30000 Pa \|/);
  assert.match(md, /\| 管段 \| 流量 Q \[m³\/s\] \| .* \| 出口温度 T \[K\] \|/);
  assert.match(md, /—/); // 缺失的持液率显示破折号而不是 0
  // 极值行（独立成节）
  assert.match(md, /## 极值\n\n\| 指标 \| 位置 \| 值 \|/);
  assert.match(md, /稳态最高节点压力 \| 节点 A \| 30000 Pa \|/);
  assert.match(md, /稳态最低节点压力 \| 节点 B \| 10000 Pa \|/);
  assert.match(md, /稳态最大管段压降 \| 管段 P1 \| 20000 Pa \|/);
  assert.match(md, /瞬态压力峰值 \| 节点 A @ t=0\.5 \| 40000 Pa \|/);
  assert.match(md, /瞬态压力谷值 \| 节点 A @ t=1 \| 5000 Pa \|/);
  assert.match(md, /瞬态流量峰值 \| 管段 P1 @ t=0\.5 \| 0\.002 m³\/s \|/);
});

test('buildReport: 未求解部分诚实标注，油田单位制换算极值', () => {
  const md = buildReport({
    caseName: '', unitSystem: UNIT_SYSTEMS.OILFIELD, model: REPORT_MODEL,
    steady: REPORT_STEADY, transient: null,
  });
  assert.match(md, /- 算例：未命名/);
  assert.match(md, /- 内核版本：未知/);
  assert.match(md, /## 瞬态时序\n\n未求解。/);
  assert.match(md, /稳态最高节点压力 \| 节点 A \| .* psi \|/);
  const rows = extremeRows({ steady: REPORT_STEADY, unitSystem: UNIT_SYSTEMS.OILFIELD });
  const hi = rows.find((r) => r.metric === '稳态最高节点压力');
  assert.ok(hi.value.endsWith('psi'));
  // fmtDisplay 保留 6 位有效数字，容差按显示精度取
  assert.ok(Math.abs(Number(hi.value.replace(' psi', ''))
    - toDisplay(3e4, 'pressure', 'oilfield')) < 1e-4);
});

test('extremeRows: 空结果 -> 空数组（NaN 读数被过滤）', () => {
  assert.deepEqual(extremeRows({}), []);
  assert.deepEqual(extremeRows({
    steady: { nodes: [{ name: 'A', p: NaN }], pipes: [{ name: 'P', q: NaN, dp: NaN }] },
    transient: { samples: [{ t: 0, pressure: { A: NaN }, flow: {} }] },
  }), []);
});

// ---------------------------------------------------------------------------
// 6. browser fallback guard
// ---------------------------------------------------------------------------

test('downloadText: 非浏览器环境（node）抛出可识别错误', () => {
  assert.throws(() => downloadText('a.csv', 'x'), /不支持浏览器下载/);
});
