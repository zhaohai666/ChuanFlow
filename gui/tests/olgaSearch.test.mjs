/**
 * 增量 3/4：OLGA 关键字检索面板与对齐报告（断言 5/6/7）。
 *
 * 这里锁的是 GUI 搜索框与侧栏所依赖的纯函数口径：
 *   - lookup('DIAMETER') 的 FlowPath definition 数必须恰好 8（§9 断言 7：
 *     「8 而不是 3」，PIPE/SOURCE/VALVE/COMPRESSOR/LEAK/PIG/TUNING/ONESUBSEAPUMP）；
 *   - 「PID」这类查询命中的是 section 名（PIDController），不是关键字名，
 *     所以 sectionsMatching 是搜索框的第二路召回；
 *   - alignReport({}) 空输入不抛（§9 断言 6，GUI 首帧无 case 也要能画侧栏）；
 *   - unmappedSections() 恰好 18 个（§9 断言 5，补了控制器族就该红）。
 */
import test from 'node:test';
import assert from 'node:assert/strict';

import {
  OLGA_BLOCKS, lookup, search, sectionsMatching, alignReport, unmappedSections,
} from '../frontend/dist/olgaKeywords.js';

test('增量 3: 搜索 DIAMETER 在 FlowPath 有恰好 8 条 definition（§9 断言 7）', () => {
  const hits = lookup('DIAMETER');
  assert.ok(hits.length >= 8);
  const fp = hits.filter((h) => h.section === 'FlowPath');
  assert.equal(fp.length, 8, 'DIAMETER 在 FlowPath 的 definition 数（同名不同 group）');
  // 每条都带 GUI 结果列表要显示的字段：section / 类型 / 默认值 / 单位 / 厂商说明
  for (const h of fp) {
    assert.ok(h.section && h.type && h.unit);
    assert.ok('default' in h && 'desc' in h);
    assert.equal(h.name, 'DIAMETER');
  }
  // 结果列表的元数据必须来自厂商目录本体
  const vendor = OLGA_BLOCKS.FlowPath.keywords.filter((k) => k.name === 'DIAMETER');
  assert.equal(vendor.length, 8);
  for (let i = 0; i < 8; i += 1) {
    assert.equal(fp[i].desc, vendor[i].desc, `第 ${i} 条 DIAMETER 说明漂移`);
  }
});

test('增量 3: 搜索 PID 命中控制器族 section（section 名子串，非关键字名）', () => {
  // 厂商目录里没有名为 PID 的关键字——「PID」是 section 名 PIDController 的子串
  assert.deepEqual(lookup('PID'), []);
  const secs = sectionsMatching('PID');
  assert.equal(secs.length, 1);
  assert.equal(secs[0].section, 'PIDController');
  assert.equal(secs[0].cfBlock, null, '控制器族尚未映射（§9 断言 5 的 18 个空白之一）');
  assert.equal(secs[0].count, OLGA_BLOCKS.PIDController.keywords.length);
  // 控制器族关键字：SETPOINT / MODE / 三个 PID 常数都在
  const names = OLGA_BLOCKS.PIDController.keywords.map((k) => k.name);
  for (const k of ['AMPLIFICATION', 'INTEGRALCONST', 'DERIVATIVECONST', 'SETPOINT', 'MODE']) {
    assert.ok(names.includes(k), `PIDController 缺 ${k}`);
  }
  // 空查询不炸
  assert.deepEqual(sectionsMatching(''), []);
  assert.deepEqual(sectionsMatching(null), []);
});

test('增量 3: search 前缀召回与 lookup 精确召回互补（搜索框两路合并）', () => {
  const prefix = search('SETPOINT');
  assert.ok(prefix.length >= 1);
  assert.ok(prefix.some((h) => h.name === 'SETPOINT'));
  const exact = lookup('SETPOINT');
  assert.ok(exact.length >= 1);
  for (const h of exact) assert.ok(Object.prototype.hasOwnProperty.call(OLGA_BLOCKS, h.section));
});

test('增量 4: alignReport({}) 空输入不抛异常（§9 断言 6，GUI 首帧可画）', () => {
  let r;
  assert.doesNotThrow(() => { r = alignReport({}); });
  assert.ok(Array.isArray(r.perBlock) && Array.isArray(r.missing) && Array.isArray(r.extra));
  assert.equal(r.perBlock.length, 11, '有映射的 section 数');
  assert.equal(r.extra.length, 0);
  for (const b of r.perBlock) {
    assert.equal(b.coverage, 0);
    assert.equal(b.matched, 0);
  }
});

test('增量 4: unmappedSections 恰好 18 个（§9 断言 5，控制器族是最大空白）', () => {
  const u = unmappedSections();
  assert.equal(u.length, 18);
  assert.equal(u[0].olgaBlock, 'CascadeController');
  assert.equal(u[0].keywords, 35);
  // 对齐报告侧栏的「未命中键可点击→预填搜索框」链路：missing 的每个键名
  // 都必须能被 lookup 找回（否则点击后搜索框是空的）
  const r = alignReport({});
  const names = new Set([...u.map((s) => s.olgaBlock)]);
  assert.ok(names.has('PIDController'));
  for (const m of r.missing.slice(0, 50)) {
    assert.ok(lookup(m.keyword).length > 0, `missing ${m.keyword} 无法反查`);
  }
});

test('增量 4: 带 case 键的 alignReport 覆盖率单调上升（侧栏刷新口径）', () => {
  const empty = alignReport({});
  const some = alignReport({ pipes: ['DIAMETER', 'LENGTH'] });
  const fpSome = some.perBlock.find((b) => b.olgaBlock === 'FlowPath');
  const fpEmpty = empty.perBlock.find((b) => b.olgaBlock === 'FlowPath');
  assert.ok(fpSome.coverage > fpEmpty.coverage);
  assert.ok(fpSome.matched > 0);
  // extra：内核自研键（OLGA 没有）也要进侧栏的「我们多出的键」列表
  const mine = alignReport({ pipes: ['totallyCustomKey'] });
  assert.ok(mine.extra.some((e) => e.keyword === 'TOTALLYCUSTOMKEY'));
});
