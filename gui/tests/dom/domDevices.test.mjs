/**
 * §5.281 新点元设备族的 A 级 DOM 冒烟（mock IPC，无需内核）：加设备 →
 * 字典出现对应顶层块 → 属性面板字段可编辑 → 应用字典 round-trip 回填 →
 * 画布图元出现。每族一条，与 domSmoke.test.mjs 同层同策略：无 Chrome 时
 * 全部 skip、exit 0。运行：node --test gui/tests/dom/domDevices.test.mjs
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

async function begin(t) {
  if (noChrome) { t.skip('no chrome'); return false; }
  await session.page.reload();
  return true;
}

const ev = (expr) => session.cdp.evaluate(expr);
const js = (v) => JSON.stringify(v);
const clickId = (id) => ev(`document.getElementById(${js(id)}).click()`);
const caseText = () => ev(`document.getElementById('caseText').value`);
const glyphCount = (cls) =>
  ev(`document.querySelectorAll('#networkCanvas g.${cls}').length`);

async function selectPipeP1() {
  const found = await ev(`(() => {
    const row = [...document.querySelectorAll('#projectTree .row[data-tree-id^="pipe:"]')]
      .find(r => r.textContent.includes('P1'));
    if (!row) return false;
    row.click();
    return true;
  })()`);
  assert.ok(found, '项目树里找不到管 P1');
}

/** 属性面板按标签前缀读写 input（含列表文本框）。 */
async function readField(labelPrefix) {
  return ev(`(() => {
    const l = [...document.querySelectorAll('#propPanel label.pfield')]
      .find(x => (x.querySelector('span') || {}).textContent.startsWith(${js(labelPrefix)}));
    return l ? l.querySelector('input').value : null;
  })()`);
}
async function setField(labelPrefix, value) {
  const hit = await ev(`(() => {
    const l = [...document.querySelectorAll('#propPanel label.pfield')]
      .find(x => (x.querySelector('span') || {}).textContent.startsWith(${js(labelPrefix)}));
    if (!l) return false;
    const el = l.querySelector('input');
    el.value = ${js(value)};
    el.dispatchEvent(new Event('change', { bubbles: true }));
    return true;
  })()`);
  assert.ok(hit, `属性面板应渲染字段 ${labelPrefix}`);
}

// 每族：按钮 id、图元 class、顶层块名、块内内核键样例、可编辑字段样例。
const SPECS = [
  {
    fam: 'choke', btn: 'addChokeBtn', glyph: 'dev-choke', block: 'chokes',
    blockRe: /P1 \{ phase liquid; area 0\.0001; dischargeCoeff 0\.85;/,
    label: '相态', value: '1',
    afterRe: /P1 \{ phase gas; area 0\.0001;/,
    roundTrip: { label: '上游压力', set: '6000000', re: /upstreamPressure 6000000;/ },
  },
  {
    fam: 'apiChoke', btn: 'addApiChokeBtn', glyph: 'dev-apichoke', block: 'apiChokes',
    blockRe: /P1 \{ theory api14b; phase liquid; diameter 0\.00635;/,
    label: '理论 (0=api14b', value: '1',
    afterRe: /P1 \{ theory api11v2; phase liquid;/,
    roundTrip: { label: '油嘴直径', set: '0.0254', re: /diameter 0\.0254;/ },
  },
  {
    fam: 'twoPhaseChoke', btn: 'addTwoPhaseChokeBtn', glyph: 'dev-tpchoke',
    block: 'twoPhaseChokes',
    blockRe: /P1 \{ theory gilbert; upstreamPressure 10000000; diameter 0\.00635;/,
    label: '理论 (0=gilbert', value: '4',
    afterRe: /P1 \{ theory pilehvari;/,
    roundTrip: { label: '气液比', set: '200', re: /gasLiquidRatio 200;/ },
  },
  {
    fam: 'multiphasePumpMap', btn: 'addMultiphasePumpMapBtn', glyph: 'dev-mpumpmap',
    block: 'multiphasePumpMaps',
    blockRe: /P1 \{ gvfGrid \( 0 0\.5 1 \); fnGrid \( 4000 6000 \);/,
    label: 'GVF 网格', value: '0 0.25 0.5 0.75 1',
    afterRe: /gvfGrid \( 0 0\.25 0\.5 0\.75 1 \);/,
    roundTrip: { label: '工况转速', set: '7000', re: /operatingFn 7000;/ },
  },
  {
    // 5.475 (G2): 喷射泵属性面板专用字段（8 键，标签见 app.js DEVICE_FIELD_META）。
    fam: 'jetPump', btn: 'addJetPumpBtn', glyph: 'dev-jetpump', block: 'jetPumps',
    blockRe: /P1 \{ rho 850; nozzleArea 0\.0001; throatArea 0\.0004; throatLength 0\.2; frictionFactor 0\.02; motiveRate 0\.002; dischargePressure 2050000; suctionPressure 2000000; \}/,
    label: '喉道摩擦系数 f', value: '0.03',
    afterRe: /frictionFactor 0\.03;/,
    roundTrip: { label: '喉道长度 Lt (m)', set: '0.5', re: /throatLength 0\.5;/ },
  },
];

for (const s of SPECS) {
  test(`新点元 ${s.fam}: 加设备出块 / 图元 / 面板编辑 / round-trip 回填`, async (t) => {
    if (!await begin(t)) return;
    await selectPipeP1();
    await clickId(s.btn);
    // 1) 顶层块 + 平铺开关键都进字典；块名行独立成行（emit 约定）。
    let dict = await caseText();
    assert.match(dict, new RegExp(`^${s.block}\\s*$`, 'm'), `字典应出现 ${s.block} 块`);
    assert.match(dict, s.blockRe, `块内容应带内核键名：${dict.slice(-400)}`);
    // 2) 画布图元出现（一条管一个 glyph）。
    assert.equal(await glyphCount(s.glyph), 1, `${s.glyph} 图元应出现`);
    // 3) 属性面板词键可编辑：改枚举 → 块内词同步。
    assert.equal(await readField(s.label) !== null, true, `${s.label} 字段应渲染`);
    await setField(s.label, s.value);
    dict = await caseText();
    assert.match(dict, s.afterRe, `改 ${s.label}=${s.value} 后块应更新`);
    // 4) 再改一个标量字段，取整段字典做 round-trip：应用后回填一致。
    await setField(s.roundTrip.label, s.roundTrip.set);
    dict = await caseText();
    assert.match(dict, s.roundTrip.re);
    await ev(`document.getElementById('applyDictBtn').click()`);
    await session.cdp.waitFor(`/字典已应用到模型/.test(document.getElementById('status').textContent)`, 6000);
    await selectPipeP1();
    assert.equal(await readField(s.label), s.value, '词键枚举应回填');
    assert.equal(await readField(s.roundTrip.label), s.roundTrip.set, '标量应回填');
    // 应用后模型再序列化与原字典逐字节一致（round-trip 稳定）。
    assert.equal(await caseText(), dict, '应用字典后再序列化应恒等');
    assert.equal(await glyphCount(s.glyph), 1, '回填后图元仍在');
  });
}

test('新点元移除：removeDeviceBtn 带走油嘴/泵图块，几何键保留', async (t) => {
  if (!await begin(t)) return;
  await selectPipeP1();
  for (const s of SPECS) await clickId(s.btn);
  let dict = await caseText();
  for (const s of SPECS) assert.ok(dict.includes(s.block), `缺块 ${s.block}`);
  await clickId('removeDeviceBtn');
  dict = await caseText();
  for (const s of SPECS) {
    assert.ok(!new RegExp(`^${s.block}\\s*$`, 'm').test(dict), `${s.block} 块应消失`);
  }
  assert.ok(!/chokeArea|apiChokeDiameter|tpChokeDiameter|mpOperatingGvf|gvfGrid|jetNozzleArea/.test(dict),
    '新族平铺键应全部消失');
  assert.match(dict, /length 20;/, '几何键必须保留');
  assert.match(dict, /diameter 0\.02;/, '几何键必须保留');
  assert.equal(await ev(`document.querySelectorAll('#networkCanvas g[class*="dev-choke"], #networkCanvas g[class*="dev-api"], #networkCanvas g[class*="dev-tp"], #networkCanvas g[class*="dev-mpump"], #networkCanvas g[class*="dev-jetpump"]').length`), 0);
});
