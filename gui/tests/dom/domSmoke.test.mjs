/**
 * 零依赖浏览器 DOM 冒烟测试层 —— GUI 测试清单的第一批 25 条
 * A 级冒烟用例。用 node:test + node:assert 驱动系统 Chrome（经 harness.mjs 的
 * CDP 客户端），页面加载 gui/frontend/dist 并注入 __TAURI_INTERNALS__.invoke
 * mock，不依赖任何内核二进制。
 *
 * 运行：node --test gui/tests/dom/domSmoke.test.mjs
 * 无 Chrome 时（launchChrome 抛 NO_CHROME）全部用例 skip，exit 0。
 */

import test, { before, after } from 'node:test';
import assert from 'node:assert/strict';
import path from 'node:path';
import { fileURLToPath } from 'node:url';
import { startServer, launchChrome, connectCdp, newPage } from './harness.mjs';

const HERE = path.dirname(fileURLToPath(import.meta.url));
const DIST = path.resolve(HERE, '../../frontend/dist');

let session = null;
let noChrome = false;

before(async () => {
  let server = null;
  try {
    server = await startServer(DIST);
    const chrome = await launchChrome();
    const cdp = await connectCdp(chrome.port);
    const page = await newPage(cdp, { url: server.url, distDir: DIST });
    session = { server, chrome, cdp, page };
  } catch (e) {
    if (server) await server.close();
    if (e && e.code === 'NO_CHROME') { noChrome = true; return; }
    throw e;
  }
});

after(async () => {
  if (!session) return;
  session.cdp.close();
  session.chrome.kill();
  await session.server.close();
});

/** 每条用例从干净页面开始：重新导航并等待应用就绪。 */
async function begin(t) {
  if (noChrome) { t.skip('no chrome'); return false; }
  await session.page.reload();
  return true;
}

const ev = (expr) => session.cdp.evaluate(expr);
const waitFor = (expr, ms = 6000) => session.cdp.waitFor(expr, ms);
const js = (v) => JSON.stringify(v);

const clickId = (id) => ev(`document.getElementById(${js(id)}).click()`);
const clickSel = (sel) => ev(`document.querySelector(${js(sel)}).click()`);
const text = (sel) => ev(`(document.querySelector(${js(sel)}) || {}).textContent || ''`);

/** 设值并派发事件（默认 change）。 */
async function setInput(sel, value, evt = 'change') {
  await ev(`(() => {
    const el = document.querySelector(${js(sel)});
    el.value = ${js(value)};
    el.dispatchEvent(new Event(${js(evt)}, { bubbles: true }));
  })()`);
}

/** 属性面板里按标签前缀找 numInput 的 input 选择器。 */
const propFieldSel = (labelPrefix) =>
  `[...document.querySelectorAll('#propPanel label.pfield')]`
  + `.find(l => (l.querySelector('span') || {}).textContent?.startsWith(${js(labelPrefix)}))?.querySelector('input')`;

/** viewBox 坐标 → 视口（client）坐标。 */
const svgToClient = (vx, vy) => ev(`(() => {
  const svg = document.getElementById('networkCanvas');
  const pt = svg.createSVGPoint(); pt.x = ${vx}; pt.y = ${vy};
  const c = pt.matrixTransform(svg.getScreenCTM());
  return { x: c.x, y: c.y };
})()`);

async function canvasClickAt(vx, vy) {
  const { x, y } = await svgToClient(vx, vy);
  await ev(`(() => {
    const svg = document.getElementById('networkCanvas');
    svg.dispatchEvent(new MouseEvent('click', { clientX: ${x}, clientY: ${y}, bubbles: true }));
  })()`);
}

async function canvasPointerDownAt(vx, vy) {
  const { x, y } = await svgToClient(vx, vy);
  await ev(`(() => {
    const svg = document.getElementById('networkCanvas');
    svg.dispatchEvent(new PointerEvent('pointerdown',
      { clientX: ${x}, clientY: ${y}, bubbles: true, pointerId: 7, buttons: 1 }));
  })()`);
}

async function canvasPointerMoveTo(vx, vy) {
  const { x, y } = await svgToClient(vx, vy);
  await ev(`(() => {
    const svg = document.getElementById('networkCanvas');
    svg.dispatchEvent(new PointerEvent('pointermove',
      { clientX: ${x}, clientY: ${y}, bubbles: true, pointerId: 7, buttons: 1 }));
  })()`);
}

async function canvasPointerUp() {
  await ev(`document.getElementById('networkCanvas')
    .dispatchEvent(new PointerEvent('pointerup', { bubbles: true, pointerId: 7 }))`);
}

const nodeCount = () => ev(`document.querySelectorAll('#networkCanvas g.node').length`);
const edgeCount = () => ev(`document.querySelectorAll('#networkCanvas line.edge').length`);
const caseText = () => ev(`document.getElementById('caseText').value`);

/** 默认模型节点坐标（freshModel(DEFAULT_CASE)：A(90,120) B(290,120) E(490,120)）。 */
const PT = { A: [90, 120], B: [290, 120], E: [490, 120] };

async function selectTreeRow(prefix, labelIncludes) {
  const found = await ev(`(() => {
    const rows = [...document.querySelectorAll('#projectTree .row[data-tree-id^="${prefix}:"]')];
    const row = ${js(labelIncludes)} ? rows.find(r => r.textContent.includes(${js(labelIncludes)})) : rows[0];
    if (!row) return false;
    row.click();
    return true;
  })()`);
  assert.ok(found, `项目树里找不到 ${prefix} 行（${labelIncludes || ''}）`);
}

// ---------------------------------------------------------------------------
// §5 第一批 25 条冒烟
// ---------------------------------------------------------------------------

test('1 启动：项目树两组 + 状态区就绪（T0）', async (t) => {
  if (!await begin(t)) return;
  const tree = await text('#projectTree');
  assert.match(tree, /流体物性/);
  assert.match(tree, /1D 生产管网/);
  assert.match(await text('#status'), /就绪/);
  assert.equal(await nodeCount(), 3);
  assert.equal(await edgeCount(), 2);
});

test('2 13 个主标签逐个点，每次仅一个 .tab-page.active（T0-01）', async (t) => {
  if (!await begin(t)) return;
  const tabs = await ev(`[...document.querySelectorAll('#mainTabs .tab')].map(b => b.dataset.tab)`);
  assert.equal(tabs.length, 13);
  for (const tab of tabs) {
    await ev(`document.querySelector('#mainTabs [data-tab=${js(tab)}]').click()`);
    const r = await ev(`({
      n: document.querySelectorAll('.tab-page.active').length,
      id: (document.querySelector('.tab-page.active') || {}).id || '',
    })`);
    assert.equal(r.n, 1, `tab ${tab} 切换后 active 数应为 1`);
    assert.equal(r.id, `tab-${tab}`);
  }
});

test('3 深浅主题互切，html[data-theme] 与 #tbTheme 同步（T0-05）', async (t) => {
  if (!await begin(t)) return;
  assert.equal(await ev(`document.documentElement.dataset.theme`), 'dark');
  await clickId('tbTheme');
  assert.equal(await ev(`document.documentElement.dataset.theme`), 'light');
  assert.equal(await text('#tbTheme'), '主题：浅');
  await clickId('tbTheme');
  assert.equal(await ev(`document.documentElement.dataset.theme`), 'dark');
  assert.equal(await text('#tbTheme'), '主题：深');
  await clickId('menuThemeLight');
  assert.equal(await ev(`document.documentElement.dataset.theme`), 'light');
  await clickId('menuThemeDark');
  assert.equal(await ev(`document.documentElement.dataset.theme`), 'dark');
});

test('4 SI→油田→SI 往返，#unitChip 与节点标签回到原值（T0-06）', async (t) => {
  if (!await begin(t)) return;
  const before = await ev(`document.querySelector('#networkCanvas g.node text').textContent`);
  assert.match(before, /Pa/);
  await clickId('tbUnits');
  assert.equal(await text('#unitChip'), '单位 油田');
  const oil = await ev(`document.querySelector('#networkCanvas g.node text').textContent`);
  assert.match(oil, /psi/);
  assert.notEqual(oil, before);
  await clickId('tbUnits');
  assert.equal(await text('#unitChip'), '单位 SI');
  const after = await ev(`document.querySelector('#networkCanvas g.node text').textContent`);
  assert.equal(after, before);
});

test('5 折叠/展开左右栏，条带可见性切换并复原（T0-07）', async (t) => {
  if (!await begin(t)) return;
  const disp = (id) => ev(`getComputedStyle(document.getElementById(${js(id)})).display`);
  assert.equal(await disp('expandLeft'), 'none');
  assert.notEqual(await disp('dockLeft'), 'none');
  await clickId('collapseLeft');
  assert.equal(await ev(`document.querySelector('.workspace').classList.contains('no-left')`), true);
  assert.equal(await disp('dockLeft'), 'none');
  assert.notEqual(await disp('expandLeft'), 'none');
  await clickId('expandLeft');
  assert.equal(await ev(`document.querySelector('.workspace').classList.contains('no-left')`), false);
  assert.notEqual(await disp('dockLeft'), 'none');
  await clickId('collapseRight');
  assert.equal(await ev(`document.querySelector('.workspace').classList.contains('no-right')`), true);
  assert.equal(await disp('dockRight'), 'none');
  assert.notEqual(await disp('expandRight'), 'none');
  await clickId('expandRight');
  assert.equal(await ev(`document.querySelector('.workspace').classList.contains('no-right')`), false);
  assert.notEqual(await disp('dockRight'), 'none');
});

test('6 画布空白点击 ×3 → .node 数 +3（T2-01）', async (t) => {
  if (!await begin(t)) return;
  const base = await nodeCount();
  for (const [x, y] of [[700, 450], [760, 500], [820, 450]]) {
    await canvasClickAt(x, y);
  }
  assert.equal(await nodeCount(), base + 3);
});

test('7 依次点两节点 → 出现 1 条管线（T2-02）', async (t) => {
  if (!await begin(t)) return;
  const base = await edgeCount();
  await canvasPointerDownAt(...PT.A);
  await canvasPointerUp();
  await canvasPointerDownAt(...PT.B);
  await canvasPointerUp();
  assert.equal(await edgeCount(), base + 1);
  assert.match(await caseText(), /P3 \{ from A; to B;|P\d+ \{ from A; to B;/);
});

test('8 拖动节点到画布外 → 坐标被钳位（T2-03）', async (t) => {
  if (!await begin(t)) return;
  await canvasPointerDownAt(...PT.A);
  await canvasPointerMoveTo(2000, -500);
  await canvasPointerUp();
  const pos = await ev(`(() => {
    const g = [...document.querySelectorAll('#networkCanvas g.node')]
      .find(x => x.querySelector('text').textContent.startsWith('A'));
    const c = g.querySelector('circle');
    return { x: Number(c.getAttribute('cx')), y: Number(c.getAttribute('cy')) };
  })()`);
  assert.equal(pos.x, 888);
  assert.equal(pos.y, 12);
});

test('9 Delete 删除选中节点 → 关联管与源一并消失（T2-04/05）', async (t) => {
  if (!await begin(t)) return;
  await canvasPointerDownAt(...PT.E);
  await canvasPointerUp();
  await ev(`document.dispatchEvent(new KeyboardEvent('keydown', { key: 'Delete', bubbles: true }))`);
  assert.equal(await nodeCount(), 2);
  assert.equal(await edgeCount(), 0);
  const text_ = await caseText();
  assert.ok(!/\brate\b/.test(text_), '源应随节点删除而消失');
  assert.ok(!/\bE\b/.test(text_.replace(/endTime/g, '')), '字典里不应再出现节点 E');
});

test('10 依次加 9 类设备 → 字典各出现对应键（T2-07..15）', async (t) => {
  if (!await begin(t)) return;
  await selectTreeRow('pipe', 'P1');
  assert.match(await text('#propPanel h3'), /管段 P1/);
  // addPumpBtn seeds the head from the network instead of stamping 25 m: a
  // blind 25 m is a 2 bar machine on the 0.1 bar sample network, where no
  // positive-pressure solution exists. Default A 30000 / B 20000 -> spread
  // 10000 Pa -> round(0.5 * 10000 / (850 * 9.81), 2) = 0.6 m.
  const steps = [
    ['addValveBtn', /\bvalve 20;/],
    ['addPumpBtn', /pumpHead 0\.6; pumpRate 0\.0003;/],
    ['addRodPumpBtn', /rodPlungerDiameter 0\.038;/],
    ['addJetPumpBtn', /jetPumps[\s\S]*nozzleArea/],
    ['addPcpBtn', /pcpPumps[\s\S]*cavityVolume/],
    ['addPlungerGasLiftBtn', /plungerGasLifts[\s\S]*gasVolumePerCycle/],
    ['addSeparatorBtn', /separators[\s\S]*feedRate/],
  ];
  for (const [btn, re] of steps) {
    await clickId(btn);
    const dict = await caseText();
    assert.match(dict, re, `${btn} 后字典应出现对应设备键`);
  }
  // The separator row carries a blackoil flash fill, so from here on the
  // network IS tabulated: the compressor's up-front gate no longer applies and
  // the writer must run (10b grades the refusal on a clean constant-property
  // network, and the same writer once a marched fluid exists).
  await clickId('addCompressorBtn');
  assert.match(await caseText(), /pressureRatio 2;/,
    '声明黑油后压缩机应可写入');
});

test('10b 常物性网络的设备前置门：气举阀 / 压缩机先拒后可写（T2-09 / T2-15）', async (t) => {
  if (!await begin(t)) return;
  await selectTreeRow('pipe', 'P1');
  const base = await caseText();
  for (const [btn, msg, key] of [
    ['addGasLiftBtn', /气举阀需要可输运气体的流体/, 'liftDomePressure'],
    ['addCompressorBtn', /压缩机需要黑油\/PVT 物性与温度/, 'pressureRatio'],
  ]) {
    await clickId(btn);
    assert.match(await text('#status'), msg, `${btn} 应给前置拒绝`);
    assert.ok(!(await caseText()).includes(key),
      `${btn} 被拒时不得往字典写 ${key}`);
  }
  // a tabulated fluid opens both gates
  const bo = base.replace('fluid { rho 850; mu 0.1; }',
    'fluid { blackoil { gasGravity 0.75; oilDensity 850; gor 180; ' +
    'waterCut 0.05; temperature 340; } }');
  assert.ok(bo !== base, '默认字典里找不到流体行');
  await ev(`(() => {
    const el = document.getElementById('caseText');
    el.value = ${js(bo)};
    document.getElementById('applyDictBtn').click();
  })()`);
  await waitFor(`/字典已应用到模型|校验失败/.test(document.getElementById('status').textContent)`);
  assert.match(await text('#status'), /字典已应用到模型/);
  await selectTreeRow('pipe', 'P1');
  await clickId('addGasLiftBtn');
  assert.match(await caseText(), /liftDomePressure 16000000;/,
    '黑油网络下气举阀应可写入');
  await clickId('addCompressorBtn');
  assert.match(await caseText(), /pressureRatio 2;/,
    '黑油网络下压缩机应可写入');
});

test('11 移除设备 → 设备键整块消失、几何键仍在（T2-16）', async (t) => {
  if (!await begin(t)) return;
  await selectTreeRow('pipe', 'P1');
  await clickId('addValveBtn');
  await clickId('addPumpBtn');
  assert.match(await caseText(), /\bvalve 20;/);
  await clickId('removeDeviceBtn');
  const dict = await caseText();
  assert.ok(!/\bvalve\s/.test(dict), 'valve 键应消失');
  assert.ok(!/pumpHead/.test(dict), 'pumpHead 键应消失');
  assert.match(dict, /length 20;/);
  assert.match(dict, /diameter 0\.02;/);
});

test('12 改管长/内径 → caseText 同步且本地校验通过（T3-02）', async (t) => {
  if (!await begin(t)) return;
  await selectTreeRow('pipe', 'P1');
  await ev(`(() => { const el = ${propFieldSel('管长')}; el.value = '25'; el.dispatchEvent(new Event('change', { bubbles: true })); })()`);
  await ev(`(() => { const el = ${propFieldSel('内径')}; el.value = '0.03'; el.dispatchEvent(new Event('change', { bubbles: true })); })()`);
  const dict = await caseText();
  assert.match(dict, /length 25;/);
  assert.match(dict, /diameter 0\.03;/);
  await clickId('validateBtn');
  await waitFor(`/本地校验通过/.test(document.getElementById('status').textContent)`);
  assert.match(await text('#status'), /本地校验通过：3 节点 \/ 2 管道/);
});

test('13 改节点压力 → 画布标签与字典同时更新（T3-01/10）', async (t) => {
  if (!await begin(t)) return;
  await selectTreeRow('node', 'A');
  await ev(`(() => { const el = ${propFieldSel('边界压力')}; el.value = '45000'; el.dispatchEvent(new Event('change', { bubbles: true })); })()`);
  assert.match(await caseText(), /A \{ pressure 45000; \}/);
  const label = await ev(`[...document.querySelectorAll('#networkCanvas g.node text')]
    .map(x => x.textContent).find(s => s.startsWith('A'))`);
  assert.match(label, /45000/);
});

test('14 保温层厚度列表非法 → 报错且不写入字典（T3-07，见文件头说明）', async (t) => {
  if (!await begin(t)) return;
  await selectTreeRow('pipe', 'P1');
  const before = await caseText();
  assert.ok(!/insulation/.test(before));
  const hit = await ev(`(() => {
    const el = ${propFieldSel('insulThickness')};
    if (!el) return false;
    el.value = '0.05,0.05';
    el.dispatchEvent(new Event('change', { bubbles: true }));
    return true;
  })()`);
  assert.ok(hit, '属性面板应渲染 insulation 字段（E4 thermal 族）');
  assert.match(await text('#status'), /无效数值：insulThickness/);
  assert.equal(await ev(`document.getElementById('status').classList.contains('error')`), true);
  assert.equal(await caseText(), before, '非法输入不得写入字典');
});

test('15 单位切换后属性面板数值同步换算（T0-06+T3）', async (t) => {
  if (!await begin(t)) return;
  await selectTreeRow('node', 'A');
  const readVal = () => ev(`(() => { const el = ${propFieldSel('边界压力')}; return el ? el.value : null; })()`);
  assert.equal(await readVal(), '30000');
  await clickId('tbUnits');
  const oil = Number(await readVal());
  assert.ok(Number.isFinite(oil) && oil > 0);
  assert.ok(Math.abs(oil - 30000 / 6894.757293168361) / 30 < 1, `油田值 ${oil} 应为 psi 换算`);
  await clickId('tbUnits');
  assert.equal(await readVal(), '30000');
});

test('16 应用字典（粘贴模板文本）→ 画布重建为对应节点数（T4-08）', async (t) => {
  if (!await begin(t)) return;
  const dict = [
    'solver { type steadyNetwork; }',
    'fluid { rho 900; mu 0.2; }',
    'nodes',
    '{',
    '    A { pressure 5.0e4; }',
    '    B { pressure 1.0e4; }',
    '    C {}',
    '    D {}',
    '}',
    'pipes',
    '{',
    '    P1 { from A; to C; length 10; diameter 0.03; }',
    '    P2 { from C; to D; length 10; diameter 0.03; }',
    '    P3 { from D; to B; length 10; diameter 0.03; }',
    '}',
    'sources { C { rate 2e-6; } }',
    'time { dt 0.1; endTime 10; reportEvery 1; }',
    '',
  ].join('\n');
  await ev(`(() => {
    const el = document.getElementById('caseText');
    el.value = ${js(dict)};
    document.getElementById('applyDictBtn').click();
  })()`);
  await waitFor(`document.querySelectorAll('#networkCanvas g.node').length === 4`);
  assert.equal(await edgeCount(), 3);
  assert.match(await text('#status'), /字典已应用到模型/);
});

test('17 仅校验非法字典 → 错误信息定位（T4-10）', async (t) => {
  if (!await begin(t)) return;
  await ev(`(() => {
    document.getElementById('caseText').value =
      'solver { type steadyNetwork; }\\nfluid { rho 850; mu 0.1; }\\n'
      + 'nodes { A { pressure 3.0e4; } B { pressure 2.0e4; } }\\n';
    document.getElementById('validateBtn').click();
  })()`);
  await waitFor(`/缺少 pipes 块/.test(document.getElementById('status').textContent)`);
  assert.match(await text('#status'), /本地校验失败[\s\S]*缺少 pipes 块/);

  await ev(`(() => {
    document.getElementById('caseText').value =
      'nodes { A { pressure 3.0e4; } }\\n'
      + 'pipes { P1 { from X; to A; length 10; diameter 0.02; } }\\n';
    document.getElementById('validateBtn').click();
  })()`);
  await waitFor(`/起点 X 不存在/.test(document.getElementById('status').textContent)`);
  assert.match(await text('#status'), /管 P1 起点 X 不存在/);
});

test('18 恢复示例 → 回到默认三节点（T4-11）', async (t) => {
  if (!await begin(t)) return;
  await canvasClickAt(700, 450);
  assert.equal(await nodeCount(), 4);
  await clickId('resetBtn');
  await waitFor(`document.querySelectorAll('#networkCanvas g.node').length === 3`);
  const dict = await caseText();
  assert.match(dict, /steadyNetwork/);
  assert.match(dict, /P1 \{ from A; to E;/);
});

test('19 流动保障勾选 hydrate → 字典出现/移除块（T6-02/03）', async (t) => {
  if (!await begin(t)) return;
  const values = {
    curveA: '1.2', curveB: '500', growthRate: '1e-5',
    dissociationRate: '1e-6', gasContent: '0.05', latentHeat: '1e8',
  };
  await ev(`(() => {
    const chk = document.getElementById('fa-hydrate-on');
    chk.checked = true;
    chk.dispatchEvent(new Event('change', { bubbles: true }));
    const v = ${js(values)};
    for (const [k, val] of Object.entries(v)) document.getElementById('fa-hydrate-' + k).value = val;
    document.getElementById('faApplyBtn').click();
  })()`);
  await waitFor(`/hydrate\\s*\\{/.test(document.getElementById('caseText').value)`);
  assert.match(await caseText(), /hydrate\s*\{/);
  assert.match(await text('#status'), /已应用流动保障声明/);

  await ev(`(() => {
    document.getElementById('fa-hydrate-on').checked = false;
    document.getElementById('faApplyBtn').click();
  })()`);
  await waitFor(`!/hydrate\s*\{/.test(document.getElementById('caseText').value)`);
  assert.ok(!/hydrate\s*\{/.test(await caseText()));
});

test('20 日程编辑器加两段事件 → valveSchedule 生成；ESD 预设生成 STEP 对（T13-05/06）', async (t) => {
  if (!await begin(t)) return;
  await ev(`document.getElementById('schedPipeSel').value = 'P1'`);
  await clickId('schedAddValveBtn');
  await waitFor(`!!document.querySelector('#schedBody .sched-valve[data-pipe="P1"]')`);
  await ev(`document.querySelector('#schedBody .sched-valve[data-pipe="P1"] .sched-add-ev').click()`);
  await waitFor(`document.querySelectorAll('#schedBody .sched-valve[data-pipe="P1"] .sched-evrow[data-i]').length === 2`);
  await ev(`(() => {
    const rows = document.querySelectorAll('#schedBody .sched-valve[data-pipe="P1"] .sched-evrow[data-i]');
    rows[1].querySelector('.sched-t').value = '5';
    rows[1].querySelector('.sched-v').value = '200';
  })()`);
  await clickId('schedApplyBtn');
  await waitFor(`/valveSchedule/.test(document.getElementById('caseText').value)`);
  assert.match(await caseText(), /valveSchedule/);

  await clickId('schedEsdBtn');
  await waitFor(`document.querySelectorAll('#schedBody .sched-valve[data-pipe="P1"] .sched-evrow[data-i]').length === 3`);
  const rows = await ev(`[...document.querySelectorAll('#schedBody .sched-valve[data-pipe="P1"] .sched-evrow[data-i]')]
    .map(r => ({ t: r.querySelector('.sched-t').value, k: r.querySelector('.sched-v').value }))`);
  assert.deepEqual(rows.map(r => r.t), ['0', '5', '5'], 'ESD 应生成相等相邻 t 的 STEP 对');
  await clickId('schedApplyBtn');
  await waitFor(`/1000000000000/.test(document.getElementById('caseText').value)`);
  assert.match(await caseText(), /valveSchedule/);
});

test('21 OLGA 搜索 DIAMETER → 命中非空，点击插入字典（T13-02/03）', async (t) => {
  if (!await begin(t)) return;
  await setInput('#olgaSearch', 'DIAMETER', 'input');
  await waitFor(`document.querySelectorAll('#olgaSearchResults .olga-hit').length > 0`);
  const n = await ev(`document.querySelectorAll('#olgaSearchResults .olga-hit').length`);
  assert.ok(n > 0);
  await ev(`document.querySelector('#olgaSearchResults .olga-hit').click()`);
  await waitFor(`/DIAMETER;/.test(document.getElementById('caseText').value)`);
  assert.match(await caseText(), /DIAMETER;/);
  assert.match(await text('#status'), /已插入 case 字典/);
});

test('22 新建工况 + 编辑一个覆盖项 → 树与列表同时出现（T9-01/02）', async (t) => {
  if (!await begin(t)) return;
  await clickId('scenAddBtn');
  await waitFor(`document.querySelectorAll('#scenList .scen-item').length === 1`);
  assert.match(await text('#projectTree'), /工况 \(1\)/);
  await ev(`document.getElementById('scenAddOv').click()`);
  await waitFor(`!!document.querySelector('#scenEdit select[data-f="param"]')`);
  assert.match(await text('#scenList .scen-item'), /1 项/);
  const treeAfter = await text('#projectTree');
  assert.match(treeAfter, /工况/);
});

test('23 新建参数集 → 导出 JSON → 导入回来条目数一致（T10-01/04/05）', async (t) => {
  if (!await begin(t)) return;
  await clickId('psAddBtn');
  await waitFor(`document.querySelectorAll('#psList .scen-item').length === 1`);
  await clickId('psExportBtn');
  await waitFor(`/已导出/.test(document.getElementById('psStatus').textContent)`);
  await clickId('psImportBtn');
  await waitFor(`/已导入 1 个参数集/.test(document.getElementById('psStatus').textContent)`);
  assert.equal(await ev(`document.querySelectorAll('#psList .scen-item').length`), 1);
});

test('24 单位切换后监测曲线刻度同步换算（T14-03+T0-06）', async (t) => {
  if (!await begin(t)) return;
  // 等 mock 的 default_engines 解析落位（引擎路径非空才能启动作业）。
  await waitFor(`document.getElementById('exePath').value.length > 0`);
  await clickId('tbRunSteady');
  await waitFor(`!!document.querySelector('#nodeChart svg')`, 10000);
  const chartTexts = () => ev(`[...document.querySelectorAll('#nodeChart svg text')].map(t => t.textContent)`);
  const si = await chartTexts();
  assert.ok(si.includes('30000'), `SI 刻度应含 30000：${si.join(',')}`);
  await clickId('tbUnits');
  const oil = await chartTexts();
  assert.ok(oil.includes('4.351'), `油田刻度应含 4.351 psi：${oil.join(',')}`);
  assert.ok(!oil.includes('30000'));
  await clickId('tbUnits');
  const back = await chartTexts();
  assert.deepEqual(back, si);
});

test('25 面板折叠状态下切标签 → 折叠态保持、不布局错乱（T0-01/07 组合）', async (t) => {
  if (!await begin(t)) return;
  await clickId('collapseLeft');
  await clickId('collapseRight');
  await ev(`document.querySelector('#mainTabs [data-tab="dict"]').click()`);
  const r = await ev(`(() => {
    const ws = document.querySelector('.workspace');
    const disp = (id) => getComputedStyle(document.getElementById(id)).display;
    return {
      noLeft: ws.classList.contains('no-left'),
      noRight: ws.classList.contains('no-right'),
      active: (document.querySelector('.tab-page.active') || {}).id || '',
      dockLeft: disp('dockLeft'),
      dockRight: disp('dockRight'),
      expandLeft: disp('expandLeft'),
      dictVisible: disp('tab-dict'),
      caseTextVisible: (() => { const el = document.getElementById('caseText'); return el.clientWidth > 0 && el.clientHeight > 0; })(),
    };
  })()`);
  assert.equal(r.noLeft, true);
  assert.equal(r.noRight, true);
  assert.equal(r.active, 'tab-dict');
  assert.equal(r.dockLeft, 'none');
  assert.equal(r.dockRight, 'none');
  assert.notEqual(r.expandLeft, 'none');
  assert.notEqual(r.dictVisible, 'none');
  assert.equal(r.caseTextVisible, true, '折叠态下字典页不应布局错乱');
  await clickId('expandLeft');
  await clickId('expandRight');
  assert.equal(await ev(`document.querySelector('.workspace').classList.contains('no-left')`), false);
});

// ---------------------------------------------------------------------------
// §5.403 E6：六个「嵌套管段子字典」（controllers / leak / heatExchanger /
// insulation / survey / tracerInjection）+ 算例级 tracers{} 的属性面板化。
// 字段表与守卫逐条对应内核读点（src/1d/src/network.cpp 5258-5921 / 6234-6290）；
// 面板只生成内核语法吃得下的键值，并在写回前挡下内核会 cfFatal 的组合。
// ---------------------------------------------------------------------------

/** 项目树选中管段（与 domDevices 同法），并等六个子块分组渲染出来。 */
async function selectPipe(name = 'P1') {
  const found = await ev(`(() => {
    const row = [...document.querySelectorAll('#projectTree .row[data-tree-id^="pipe:"]')]
      .find((r) => r.textContent.includes(${js(name)}));
    if (!row) return false;
    row.click();
    return true;
  })()`);
  assert.ok(found, `项目树里找不到管 ${name}`);
  await waitFor(`document.querySelectorAll('#propPanel .psub-block').length === 6`);
}

/** 批量填子块输入（id = #psub-<block>-<key>），最后一次 change 触发写回。
 *  msgRe 给出时断言「守卫拦下、字典逐字未变、#status 命中该措辞」。 */
async function fillSub(block, values, msgRe = null) {
  const before = await caseText();
  await ev(`(() => {
    const v = ${js(values)};
    let last = null;
    for (const k of Object.keys(v)) {
      const el = document.getElementById('psub-${block}-' + k);
      if (!el) throw new Error('missing input #psub-${block}-' + k);
      el.value = v[k];
      last = el;
    }
    if (last) last.dispatchEvent(new Event('change', { bubbles: true }));
  })()`);
  const after = await caseText();
  const status = await text('#status');
  if (msgRe) {
    assert.equal(after, before, `应被守卫拦下但字典变了：${status}`);
    assert.match(status, msgRe, `错误提示措辞不符：${status}`);
    return;
  }
  assert.notEqual(after, before, `写回未生效：${status}`);
}

/** 从字典里取某管段条目全文（含嵌套花括号，按深度配平）。 */
async function entryOf(name = 'P1') {
  const dict = await caseText();
  const i = dict.indexOf(name + ' {');
  assert.ok(i >= 0, `字典里没有管段 ${name}`);
  let depth = 0;
  for (let j = dict.indexOf('{', i); j < dict.length; j += 1) {
    if (dict[j] === '{') depth += 1;
    else if (dict[j] === '}') { depth -= 1; if (depth === 0) return dict.slice(i, j + 1); }
  }
  return '';
}

async function pipeLength(name = 'P1') {
  const m = (await entryOf(name)).match(/\blength\s+([0-9.eE+-]+)/);
  assert.ok(m, '管段没有 length 键');
  return Number(m[1]);
}

const clearSub = (block) =>
  ev(`document.querySelector('#propPanel .psub-block[data-block="${block}"] button').click()`);

test('26 管段面板 controllers{} → 写回、兄弟语句逐字保留、清除只删本块（E6-01/02）', async (t) => {
  if (!await begin(t)) return;
  await selectPipe('P1');
  // 内核 5568：pid 无正增益 fatal —— 面板先拒，且不得改动字典。
  await fillSub('controllers', { type: 'pid', kp: '', setpoint: '200000' }, /没有任何正增益/);
  await fillSub('controllers', { type: 'pid', kp: '1.5', ki: '0.2', setpoint: '200000', mode: '1', delay: '3' });
  let e = await entryOf('P1');
  assert.match(e, /controllers\s*\{[^}]*type pid;[^}]*kp 1.5/, e);
  assert.match(e, /\bfrom\b/, '兄弟语句 from 被吃掉');
  assert.match(e, /\bto\b/, '兄弟语句 to 被吃掉');
  assert.match(e, /\blength\b/, '兄弟语句 length 被吃掉');
  assert.match(e, /\bdiameter\b/, '兄弟语句 diameter 被吃掉');
  assert.equal((e.match(/controllers\s*\{/g) || []).length, 1, '重复写回不得新增第二个块');
  await fillSub('controllers', { mode: '9' }, /outside 1\.\.5/);   // 内核 5537 MODE 1..5
  await clearSub('controllers');
  e = await entryOf('P1');
  assert.ok(!/controllers\s*\{/.test(e), '清除后块仍在');
  assert.match(e, /\bdiameter\b/, '清除 controllers 不应动其他语句');
});

test('27 管段面板 leak{} → 开关与孔板互斥守卫照内核（E6-03）', async (t) => {
  if (!await begin(t)) return;
  await selectPipe('P1');
  await fillSub('leak', { on: '1', diameter: '0' }, /diameter 不为正/);        // 内核 5878
  await fillSub('leak', { on: '0', diameter: '0.01' }, /关闭（on 0）时不得声明/); // 内核 5882
  await fillSub('leak', { on: '1', diameter: '0.01', Cd: '2' }, /Cd 必须在/);
  await fillSub('leak', { on: '1', diameter: '0.01', Cd: '0.8' });
  let e = await entryOf('P1');
  assert.match(e, /leak\s*\{\s*on 1;[^}]*diameter 0.01;[^}]*Cd 0.8/, e);
  // 块内 diameter 与管段扁平 diameter 同名但互不干扰（内核读扁平键作管径）。
  assert.equal((e.match(/\bdiameter\b/g) || []).length, 2, '块内 + 扁平各一处');
  await fillSub('leak', { on: '0', diameter: '', Cd: '' });
  e = await entryOf('P1');
  const body = e.match(/leak\s*\{([^}]*)\}/)[1];
  assert.ok(!/diameter/.test(body), `关闭后块内仍有 diameter：${body}`);
  assert.match(e, /\bdiameter\b/, '扁平管径不得被删掉');
});

test('28 管段面板 heatExchanger{} → 类型家族与位置守卫（E6-04）', async (t) => {
  if (!await begin(t)) return;
  await selectPipe('P1');
  const L = await pipeLength('P1');
  await fillSub('heatExchanger', { type: 'setpoint', temperature: '' }, /没有温度/);       // 5270
  await fillSub('heatExchanger', { type: 'controlled', capacity: '0' }, /capacity 为 0/); // 5266
  await fillSub('heatExchanger', { type: 'setpoint', temperature: '60', absPosition: String(L * 1.5) }, /落在管外/);
  await fillSub('heatExchanger', { type: 'setpoint', temperature: '60', absPosition: '10' });
  let e = await entryOf('P1');
  assert.match(e, /heatExchanger\s*\{[^}]*type setpoint;[^}]*temperature 60/, e);
  assert.match(e, /absPosition 10/, e);
  // 词表即内核白名单（network.cpp:5261）：下拉只有两个家族，非法值根本无法产生。
  const hxTypes = await ev(`[...document.querySelectorAll('#psub-heatExchanger-type option')]
    .map((o) => o.value).filter(Boolean)`);
  assert.deepEqual(hxTypes, ['setpoint', 'controlled'], 'type 词表与内核不一致');
  // 留空 = 未声明：内核 getWordOr("type","setpoint") 落回 setpoint，缺温度同样被拒。
  await fillSub('heatExchanger', { type: '', temperature: '', absPosition: '10' }, /setpoint 卡没有温度/);
  e = await entryOf('P1');
  assert.match(e, /temperature 60/, '非法写回不得改动已有块');
  await clearSub('heatExchanger');
  assert.ok(!/heatExchanger\s*\{/.test(await entryOf('P1')), '清除失败');
});

test('29 管段面板 insulation{} / survey{} → 层栈与测斜列表（E6-05）', async (t) => {
  if (!await begin(t)) return;
  await selectPipe('P1');
  const L = await pipeLength('P1');
  await fillSub('insulation', { innerRadius: '0', thickness: '0.05', conductivity: '0.2' }, /需要正的 innerRadius/);
  await fillSub('insulation', { innerRadius: '0.1', thickness: '0.05 0.02', conductivity: '0.2' }, /每个厚度需要一个导热系数/);
  await fillSub('insulation', { innerRadius: '0.1', thickness: '0.05 0', conductivity: '0.2 0.05' }, /thickness 必须为正/);
  await fillSub('insulation', { innerRadius: '0.1', thickness: '0.05 0.02', conductivity: '0.2 0.05', outerCoefficient: '8' });
  let e = await entryOf('P1');
  assert.match(e, /insulation\s*\{[^}]*innerRadius 0.1/, e);
  assert.match(e, /thickness \(0.05 0.02\)/, e);
  assert.match(e, /conductivity \(0.2 0.05\)/, e);
  assert.match(e, /outerCoefficient 8/, e);
  await fillSub('survey', { md: '0 10 20', inclination: '0 5' }, /个测深但/);        // 5770
  await fillSub('survey', { md: `0 ${L / 2}`, inclination: '0 10' }, /管长是/);      // 5776
  await fillSub('survey', { md: `0 ${L / 2} ${L}`, inclination: '0 120 0' }, /超出 \[/); // 5786
  await fillSub('survey', { md: `0 ${L * 0.8} ${L}`, inclination: '0 10 20' });
  e = await entryOf('P1');
  assert.match(e, new RegExp(`survey\\s*\\{[^}]*md \\(0 ${L * 0.8} ${L}\\)`), e);
  assert.match(e, /inclination \(0 10 20\)/, e);
});

test('30 流动保障页 tracers{} → 管段 tracerInjection 字段按物种生成并写回（E6-06/07）', async (t) => {
  if (!await begin(t)) return;
  await ev(`(() => {
    const chk = document.getElementById('fa-tracers-on');
    chk.checked = true;
    chk.dispatchEvent(new Event('change', { bubbles: true }));
    document.getElementById('fa-tracers-names').value = 'T1 T2';
    document.getElementById('faApplyBtn').click();
  })()`);
  await waitFor(`/tracers\\s*\\{/.test(document.getElementById('caseText').value)`);
  assert.match(await caseText(), /tracers\s*\{[^}]*count 2;[^}]*names \(T1 T2\)/, 'tracers{} 未写入');
  await selectPipe('P1');
  const keys = await ev(`[...document.querySelectorAll(
      '#propPanel .psub-block[data-block="tracerInjection"] label.pfield span')].map((s) => s.textContent)`);
  assert.ok(keys.some((k) => k.startsWith('T1')) && keys.some((k) => k.startsWith('T2')),
    `注入字段未按 tracers 生成：${JSON.stringify(keys)}`);
  await fillSub('tracerInjection', { T1: '1', T2: '-0.5' }, /浓度为负/);   // 内核 5916
  await fillSub('tracerInjection', { T1: '1', T2: '0.5' });
  const e = await entryOf('P1');
  assert.match(e, /tracerInjection\s*\{\s*T1 1;[^}]*T2 0.5/, e);
  // 取消勾选并应用 → 整块 tracers{} 移除（内核没有槽位，注入块也该由用户清掉）。
  await ev(`(() => {
    document.getElementById('fa-tracers-on').checked = false;
    document.getElementById('faApplyBtn').click();
  })()`);
  await waitFor(`!/tracers\\s*\\{/.test(document.getElementById('caseText').value)`);
  assert.ok(!/tracers\s*\{/.test(await caseText()), 'tracers{} 未被移除');
});

test('31 面板提示层：内核 fatal/档位差异与兄弟键互斥在面板可见（E6-08）', async (t) => {
  if (!await begin(t)) return;
  await selectPipe('P1');
  await fillSub('controllers', { type: 'pid', kp: '1', setpoint: '200000', mode: '1' });
  await fillSub('heatExchanger', { type: 'setpoint', temperature: '55' });
  const warns = await ev(`[...document.querySelectorAll('#propPanel .psub-warn')].map((x) => x.textContent)`);
  assert.ok(warns.some((w) => w.includes('稳态求解器忽略其语义')), `缺 controllers 档位说明：${JSON.stringify(warns)}`);
  assert.ok(warns.some((w) => w.includes('瞬态内核没有管段温度场')), `缺 heatExchanger 边界说明：${JSON.stringify(warns)}`);
  // 兄弟键 elevation（扁平键，走原有高程差输入）与 survey 互斥提示：内核 6272-6290。
  await ev(`(() => {
    const l = [...document.querySelectorAll('#propPanel label.pfield')]
      .find((x) => (x.querySelector('span') || {}).textContent.startsWith('高程差'));
    l.querySelector('input').value = '5';
    l.querySelector('input').dispatchEvent(new Event('change', { bubbles: true }));
  })()`);
  await selectPipe('P1');
  const L = await pipeLength('P1');
  await fillSub('survey', { md: `0 ${L / 2} ${L}`, inclination: '0 5 10' });
  const w2 = await ev(`[...document.querySelectorAll('#propPanel .psub-warn')].map((x) => x.textContent)`);
  assert.ok(w2.some((w) => w.includes('elevation 与测斜积分一致')), `缺 survey/elevation 互斥提示：${JSON.stringify(w2)}`);
});

test('32 瞬态输出面 5.475：监测树出现「喷射泵」「全局」组与序列 id（零依赖 CDP）', async (t) => {
  if (!await begin(t)) return;
  await waitFor(`document.getElementById('transientExePath').value.length > 0`);
  await clickId('tbRunTransient');
  await waitFor(`/瞬态完成/.test(document.getElementById('status').textContent)`, 10000);
  assert.match(await text('#status'), /瞬态完成：2 帧/, '应解析 mock 的两帧瞬态输出');
  await clickId('monitorTreeBtn');
  await waitFor(`document.querySelectorAll('#monitorTree .mgroup').length > 0`);
  const groups = await ev(`[...document.querySelectorAll('#monitorTree .mgroup')].map((g) => ({
    label: (g.querySelector('b') || {}).textContent || '',
    series: [...g.querySelectorAll('input[type="checkbox"]')].map((i) => i.dataset.series),
  }))`);
  const jets = groups.find((g) => g.label === '喷射泵');
  assert.ok(jets, `监测树缺「喷射泵」组：${JSON.stringify(groups.map((g) => g.label))}`);
  for (const s of ['jet:J1:GPOWER', 'jet:J1:GSUCTION', 'jet:J1:GDIFFUSER', 'jet:J1:PPOWERIN',
    'jet:J1:PPOWEROUT', 'jet:J1:PDIFFUSEROUT', 'jet:J1:DPPOWER', 'jet:J1:DPMIXTUBE',
    'jet:J1:UTHROAT', 'jet:J1:USUCTIONIN', 'jet:J1:flowRatio', 'jet:J1:headRatio',
    'jet:J1:efficiency', 'jet:J1:ICPOWER', 'jet:J1:ICSUCTION']) {
    assert.ok(jets.series.includes(s), `喷射泵组缺序列 ${s}：${JSON.stringify(jets.series)}`);
  }
  const glob = groups.find((g) => g.label === '全局');
  assert.ok(glob, '监测树缺「全局」组');
  for (const s of ['global:RMLGT', 'global:RMTOT0', 'global:RMDEL', 'global:ABSMASSERR',
    'global:RELMASSERR', 'global:NINTGR', 'global:VOLGBL', 'global:HT']) {
    assert.ok(glob.series.includes(s), `全局组缺序列 ${s}：${JSON.stringify(glob.series)}`);
  }
  // 勾一条喷射泵/全局序列 → 图例出真值范围（parse → series 取值链路打通）。
  await ev(`(() => {
    const cb = document.querySelector('#monitorTree input[data-series="global:RMLGT"]');
    cb.checked = true;
    cb.dispatchEvent(new Event('change', { bubbles: true }));
  })()`);
  await waitFor(`/global:RMLGT/.test(document.getElementById('transientChart').textContent)`);
  assert.match(await text('#transientChart'), /global:RMLGT 998\.\.1\.00e\+3/);
});

// ---------------------------------------------------------------------------
// 5.673 GUI 增量：缺词面板 / MPI 并行入口 / 批算·敏感性面板
// ---------------------------------------------------------------------------

test('33 缺词面板：81/81 全覆盖 + 扩展块目录过滤 + 插入模板 + 不重复插入', async (t) => {
  if (!await begin(t)) return;
  await ev(`document.querySelector('#mainTabs [data-tab="dict"]').click()`);
  await waitFor(`/内核 1D 顶层块词表[^0-9]*81/.test(document.getElementById('dictCoverageSummary').textContent)`);
  const sum = await text('#dictCoverageSummary');
  assert.match(sum, /内核 1D 顶层块词表[^0-9]*81/);
  assert.match(sum, /GUI 已覆盖[^0-9]*81/);
  assert.match(sum, /缺词[^0-9]*0/);
  assert.equal(await ev(`document.querySelectorAll('#dictCoverageList .dict-cov-miss').length`), 0,
    '缺词列表应为 0 条（§5.698 已补全 36 词）');
  // 过滤扩展块模板目录（hydrateDeposit 在 36 个补全块中）
  await setInput('#dictCoverageFilter', 'hydrateDeposit', 'input');
  const extras = await ev(`[...document.querySelectorAll('#dictCoverageList .dict-extra-insert')].map(x => x.dataset.word)`);
  assert.ok(extras.includes('hydrateDeposit') && extras.length === 1,
    `过滤 hydrateDeposit 结果异常：${JSON.stringify(extras)}`);
  await clickSel('#dictCoverageList .dict-extra-insert[data-word="hydrateDeposit"]');
  await waitFor(`document.getElementById('caseText').value.includes('hydrateDeposit {')`);
  assert.match(await text('#status'), /hydrateDeposit/);
  const before = await ev(`document.getElementById('caseText').value`);
  await clickSel('#dictCoverageList .dict-extra-insert[data-word="hydrateDeposit"]');
  await waitFor(`/已有 hydrateDeposit/.test(document.getElementById('status').textContent)`);
  const after = await ev(`document.getElementById('caseText').value`);
  assert.equal(after, before, '已有块时不应再次追加');
});

test('34 并行运行入口：mpi_status → 对话框 → start_mpi_case(np=4) → 日志摘要进状态栏', async (t) => {
  if (!await begin(t)) return;
  await waitFor(`!!document.getElementById('tbRunMpi')`);
  await clickId('tbRunMpi');
  await waitFor(`!!document.getElementById('mpiDialog')`);
  const launcher = await text('#mpiLauncher');
  assert.match(launcher, /mpiexec: \/mock\/bin\/mpiexec/);
  const opts = await ev(`[...document.querySelectorAll('#mpiEngine option')].map(o => ({v:o.value, dis:o.disabled, exe:o.dataset.exe}))`);
  assert.ok(opts.some((o) => o.v === 'mpiAmr' && !o.dis && /chflow-3d-mpi-amr/.test(o.exe)),
    `MPI 内核列表异常：${JSON.stringify(opts)}`);
  assert.ok(opts.some((o) => o.v === 'mpiFlow' && o.dis), '未构建的 MPI 内核应禁用');
  // 选 mpiAmr，np=4
  await setInput('#mpiEngine', 'mpiAmr', 'change');
  await setInput('#mpiRanks', '4', 'change');
  await clickId('mpiRun');
  await waitFor(`(globalThis.__CHFLOW_MPI_CALLS__ || []).length === 1`);
  const call = await ev(`globalThis.__CHFLOW_MPI_CALLS__[0]`);
  assert.equal(call.label, 'mpi');
  assert.equal(call.np, 4);
  assert.equal(call.mpiexec, '/mock/bin/mpiexec');
  assert.match(call.exePath, /chflow-3d-mpi-amr$/);
  assert.match(call.casePath, /chflow_gui_mpi_\d+\.dict$/);
  assert.ok(await ev(`Object.keys(globalThis.__CHFLOW_VFS__).some(k => /chflow_gui_mpi_/.test(k))`),
    '并行算例字典应写入临时文件');
  await waitFor(`/MPI 并行作业完成 np=4/.test(document.getElementById('status').textContent)`, 8000);
  assert.match(await text('#status'), /imbalBefore 24 imbalAfter 1/);
  await waitFor(`document.getElementById('jobChip').textContent === '空闲'`);
  // 日志里能看到 rank 行与摘要
  await waitFor(`/MPI_AMR summary/.test(document.getElementById('logPanel').textContent)`, 8000);

  // 5.673b：退出 0 但内核自报 rank 数与请求不一致（mpiexec 风味错配）→ 状态栏报错
  await ev(`globalThis.__CHFLOW_MPI_FORCE_NP__ = 1`);
  await clickId('tbRunMpi');
  await waitFor(`!!document.getElementById('mpiDialog')`);
  await setInput('#mpiRanks', '4', 'change');
  await clickId('mpiRun');
  await waitFor(`/不一致/.test(document.getElementById('status').textContent)`, 8000);
  const mismatch = await text('#status');
  assert.match(mismatch, /内核自报 np=1/);
  assert.match(mismatch, /np=4/);
  assert.match(mismatch, /CHFLOW_MPIEXEC/);
  await ev(`globalThis.__CHFLOW_MPI_FORCE_NP__ = 0`);

  // mpiexec 缺失：按钮禁用 + 明确提示
  await ev(`globalThis.__CHFLOW_MPI_MISSING__ = true`);
  await clickId('tbRunMpi');
  await waitFor(`!!document.getElementById('mpiDialog')`);
  assert.match(await text('#mpiLauncher'), /未找到 mpiexec/);
  assert.equal(await ev(`document.getElementById('mpiRun').disabled`), true, '缺 mpiexec 时启动按钮应禁用');
  await clickId('mpiCancel');
  await ev(`globalThis.__CHFLOW_MPI_MISSING__ = false`);
});

test('35 批算·敏感性面板：两参数 × 三取值一次批算 → 结果表 + 敏感性排序', async (t) => {
  if (!await begin(t)) return;
  await ev(`document.querySelector('#mainTabs [data-tab="batch"]').click()`);
  // 行 1：管段直径 P1
  await clickId('batchAddRowBtn');
  await waitFor(`document.querySelectorAll('#batchTable tbody tr[data-row]').length === 1`);
  const row0 = await ev(`(() => { const tr = document.querySelector('#batchTable tbody tr[data-row="0"]');
    return { param: tr.querySelector('.batch-param').value, target: tr.querySelector('.batch-target').value,
      values: tr.querySelector('.batch-values').value }; })()`);
  assert.equal(row0.param, 'pipeDiameter');
  assert.equal(row0.target, 'P1');
  assert.ok(row0.values.split(',').length === 3, `默认取值应给三点：${row0.values}`);
  await setInput('#batchTable tr[data-row="0"] .batch-values', '0.016, 0.02, 0.025', 'change');
  // 行 2：源注入率（改参数后 target 自动切到 sources）
  await clickId('batchAddRowBtn');
  await waitFor(`document.querySelectorAll('#batchTable tbody tr[data-row]').length === 2`);
  await setInput('#batchTable tr[data-row="1"] .batch-param', 'sourceRate', 'change');
  await waitFor(`document.querySelector('#batchTable tr[data-row="1"] .batch-target').value === 'S1'`);
  await setInput('#batchTable tr[data-row="1"] .batch-values', '8e-7, 1e-6, 1.2e-6', 'change');
  await setInput('#batchMetric', 'maxDp', 'change');
  await clickId('batchRunBtn');
  await waitFor(`/批算完成：7 个算例/.test(document.getElementById('batchStatus').textContent)`, 8000);
  const st = await text('#batchStatus');
  assert.match(st, /失败 0、未收敛 0/);
  const rows = await ev(`document.querySelectorAll('#batchResultTable tbody tr').length`);
  assert.equal(rows, 6, '基准之外的 6 个算例都应有一行');
  const t0 = await ev(`document.querySelector('#batchResultTable tbody tr').textContent`);
  assert.match(t0, /pipeDiameter/);
  assert.match(t0, /收敛/);
  const svg = await text('#batchSensChart');
  assert.ok(/<svg|pipeDiameter@P1/.test(await ev(`document.getElementById('batchSensChart').innerHTML`)), '敏感性图应绘制 svg');
  const labels = await ev(`[...document.querySelectorAll('#batchSensChart text')].map(x=>x.textContent)`);
  const iD = labels.findIndex((x) => x.includes('pipeDiameter@P1'));
  const iS = labels.findIndex((x) => x.includes('sourceRate@S1'));
  assert.ok(iD >= 0 && iS >= 0, `敏感性标签缺失：${JSON.stringify(labels)}`);
  assert.ok(iD < iS, `敏感性应按摆幅降序（管径 45% > 源 40%）：${JSON.stringify(labels)}`);

  // 负取值拒收（前端守卫，不发批算）
  await setInput('#batchTable tr[data-row="0"] .batch-values', '-1, 0.02', 'change');
  await clickId('batchRunBtn');
  await waitFor(`/取值必须是正数/.test(document.getElementById('batchStatus').textContent)`);
});

// ---------------------------------------------------------------------------
// 5.702 GUI 全部引擎面板
// ---------------------------------------------------------------------------
test('35 全部引擎面板：106 个 chflow-* 列表 + 过滤 soot + 运行原始输出', async (t) => {
  if (!await begin(t)) return;
  await ev(`document.querySelector('#mainTabs [data-tab="engines"]').click()`);
  await waitFor(`document.getElementById('engineCoverage').textContent.includes('共 106 个 chflow-* 二进制')`);
  assert.equal(await ev(`document.querySelectorAll('#engineList .engine-row').length`), 106,
    '全部引擎列表应逐条显示 106 个二进制');
  await setInput('#engineFilter', 'soot', 'input');
  await waitFor(`document.querySelectorAll('#engineList .engine-row').length === 1`);
  assert.equal(await ev(`document.querySelector('#engineList .engine-row').dataset.bin`), 'chflow-3d-soot');
  await clickSel('#engineList .engine-row');
  assert.match(await text('#enginePath'), /chflow-3d-soot/);
  await clickId('engineRunBtn');
  await waitFor(`/mock engine ran/.test(document.getElementById('engineRunOut').textContent)`);
  const out = await text('#engineRunOut');
  assert.match(out, /成功 · exit 0 · 7 ms/);
  const calls = await ev(`globalThis.__CHFLOW_ENGINE_CALLS__ || []`);
  assert.equal(calls.length, 1);
  assert.match(calls[0].exePath, /chflow-3d-soot$/);
  assert.ok(calls[0].caseText.length > 0, '运行应把当前 case 字典传给引擎');
});
