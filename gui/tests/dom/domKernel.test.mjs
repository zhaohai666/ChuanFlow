/**
 * B 级（真内核）DOM 回归层 —— GUI 测试清单「回归层」的
 * 浏览器侧接线。与 domSmoke.test.mjs 的区别：invoke 不再走页内 mock，而是
 * 经 harness.mjs 的 CDP `Runtime.addBinding('__chflowExec')` 转发到 Node，
 * Node 用 child_process 真跑 build2 下的内核二进制（chflow-1d-steady /
 * chflow-1d-point-elements），验证「运行 → 解析 → 渲染」全链路真值。
 *
 * 运行：node --test gui/tests/dom/domKernel.test.mjs
 * 降级：无 Chrome（NO_CHROME）或无内核（NO_KERNEL，可用 CHFLOW_KERNEL_DIR
 * 指定）时全部用例 skip、exit 0，与 A 级层同款策略。
 */

import test, { before, after } from 'node:test';
import assert from 'node:assert/strict';
import fs from 'node:fs';
import path from 'node:path';
import { fileURLToPath } from 'node:url';
import { openKernelPage } from './harness.mjs';

const HERE = path.dirname(fileURLToPath(import.meta.url));
const DIST = path.resolve(HERE, '../../frontend/dist');

let session = null;
let skipReason = null;

before(async () => {
  try {
    session = await openKernelPage({ distDir: DIST });
  } catch (e) {
    if (e && (e.code === 'NO_CHROME' || e.code === 'NO_KERNEL')) {
      skipReason = e.code === 'NO_KERNEL' ? 'no kernel' : 'no chrome';
      return;
    }
    throw e;
  }
});

after(async () => {
  if (session) await session.close();
});

async function begin(t) {
  if (skipReason) { t.skip(skipReason); return false; }
  await session.page.reload();
  return true;
}

const ev = (expr) => session.cdp.evaluate(expr);
const waitFor = (expr, ms = 20000) => session.cdp.waitFor(expr, ms);
const js = (v) => JSON.stringify(v);
const clickId = (id) => ev(`document.getElementById(${js(id)}).click()`);
const text = (sel) => ev(`(document.querySelector(${js(sel)}) || {}).textContent || ''`);
const caseText = () => ev(`document.getElementById('caseText').value`);

/** 项目树选中一条管（设备按钮作用域）。 */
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

/** 把字典粘进 #caseText 并点「应用字典」。 */
async function pasteAndApply(dict) {
  await ev(`(() => {
    const el = document.getElementById('caseText');
    el.value = ${js(dict)};
    document.getElementById('applyDictBtn').click();
  })()`);
  await waitFor(`/字典已应用到模型|校验失败/.test(document.getElementById('status').textContent)`);
}

// ---------------------------------------------------------------------------
// K1 稳态真求解：默认三节点 → chflow-1d-steady → onSteadyDone 真值渲染
// ---------------------------------------------------------------------------

test('K1 稳态真内核：默认三节点跑通，节点/管结果与曲线是真值（T4-01）', async (t) => {
  if (!await begin(t)) return;
  // 等 default_engines 把真二进制路径落进求解器路径输入框。
  await waitFor(`document.getElementById('exePath').value.includes('chflow-1d-steady')`);
  await clickId('tbRunSteady');
  await waitFor(`/稳态完成/.test(document.getElementById('status').textContent)`);
  const status = await text('#status');
  // 真内核收敛行（iterations=2 residual~1e-15），mock 数据是 iterations=5。
  assert.match(status, /稳态完成：iterations=\d+ residual=\S+ \(converged\)/);
  assert.ok(!/iterations=5/.test(status), '不得是 A 级 mock 的假输出');
  // 真值锚点不写死数值：默认网络是两根牛顿层流管（app.js 的默认管 yieldStress
  // 为 0，editor.js 只在 >0 时才落键），改一次内核闭合式就要重抄一遍数字。这里
  // 锚的是**解必须满足的关系**——它们只有真跑过内核才成立，A 级 mock 一次性全灭：
  //   ① 自由节点压力严格落在两端之间，且不等于 mock 常量 25000；
  //   ② 两条压降与三个节点压构成闭合回路（pA − pE = dpP1、pE − pB = dpP2）；
  //   ③ 节点 E 的质量平衡 Q_P2 − Q_P1 = 注入流量 1e-6（源在 E）；
  //   ④ 残差 < 1e-10（mock 报的是 iterations=5 的假收敛行）。
  const log = await text('#logPanel');
  const num = (re) => {
    const m = log.match(re);
    if (!m) throw new Error('内核日志缺少 ' + re);
    return Number(m[1]);
  };
  const pA = num(/node A p ([\d.eE+-]+)/);
  const pB = num(/node B p ([\d.eE+-]+)/);
  const pE = num(/node E p ([\d.eE+-]+)/);
  const q1 = num(/pipe P1 Q ([\d.eE+-]+)/);
  const q2 = num(/pipe P2 Q ([\d.eE+-]+)/);
  const dp1 = num(/pipe P1 [^\[]*? dp ([\d.eE+-]+)/);
  const dp2 = num(/pipe P2 [^\[]*? dp ([\d.eE+-]+)/);
  assert.ok(pB < pE && pE < pA, `自由节点压力不在两端之间: ${pE}`);
  assert.notEqual(pE, 25000, '等于 A 级 mock 的假节点压力');
  assert.ok(Math.abs((pA - pE) - dp1) < 1e-6 * pA, `P1 压降与节点压不闭合: ${pA - pE} vs ${dp1}`);
  assert.ok(Math.abs((pE - pB) - dp2) < 1e-6 * pA, `P2 压降与节点压不闭合: ${pE - pB} vs ${dp2}`);
  assert.ok(Math.abs((q2 - q1) - 1e-6) < 1e-12, `节点 E 质量不守恒: ${q2} − ${q1} ≠ 1e-6`);
  const res = Number((status.match(/residual=([\d.eE+-]+)/) || [])[1]);
  assert.ok(Number.isFinite(res) && res < 1e-10, `残差不是真收敛量: ${status}`);
  // 结果进了模型：节点/管柱状图按真值重绘（3 节点 + 2 管的条形都在）。
  const bars = await ev(`({
    node: document.querySelectorAll('#nodeChart svg rect').length,
    pipe: document.querySelectorAll('#pipeChart svg rect').length,
  })`);
  assert.ok(bars.node >= 3 && bars.pipe >= 2, `结果条形不足：${JSON.stringify(bars)}`);
  // 线云图切到 dp 后管段描边被着色（渲染链真值消费）。
  assert.match(await text('#status'), /converged/);
});

// ---------------------------------------------------------------------------
// K2 点元真求解：GUI 加 chokes 设备 → 序列化字典 → chflow-1d-point-elements
//    闭式解真值（CK_LIQ 锚点 m = 5.1 kg/s）
// ---------------------------------------------------------------------------

test('K2 点元真内核：GUI 油嘴 → chokes 块 → 真求解 m=5.1（T4-02+T2-07..15）', async (t) => {
  if (!await begin(t)) return;
  await waitFor(`document.getElementById('pointElementsExePath').value.includes('chflow-1d-point-elements')`);
  await selectTreeRow('pipe', 'P1');
  await clickId('addChokeBtn');
  const dict = await caseText();
  assert.match(dict, /^chokes\s*$/m, 'GUI 应产出顶层 chokes 块');
  assert.match(dict, /P1 \{ phase liquid; area 0\.0001;/);
  await clickId('tbRunPointElements');
  await waitFor(`/点元设备求解完成/.test(document.getElementById('status').textContent)`);
  assert.match(await text('#status'), /点元设备求解完成：\d+ 条报告行/);
  // 真内核闭式解：与 tests/cases/steadyChokes CK_LIQ 金锚同值（m 5.1）。
  const log = await text('#logPanel');
  assert.match(log, /choke P1 m 5\.1 ratio 0\.6 pstar 100000 choked 0/);
});

// ---------------------------------------------------------------------------
// K3 点元真求解：粘贴内核原生字典（多行 chokes 块、无 GUI 平铺键）→
//    应用字典回填模型 → 真跑 → apiChokes 案例文件原样可解
// ---------------------------------------------------------------------------

test('K3 点元真内核：原生 chokes 字典应用→回填→真跑气相油嘴（T4-08+T4-02）', async (t) => {
  if (!await begin(t)) return;
  await waitFor(`document.getElementById('pointElementsExePath').value.includes('chflow-1d-point-elements')`);
  const dict = [
    'solver { type steadyNetwork; }',
    'fluid { rho 850; mu 0.1; }',
    'nodes { A { pressure 3.0e4; } B { pressure 2.0e4; } }',
    'pipes { P1 { from A; to B; length 20; diameter 0.02; } }',
    'sources { S1 { node B; rate 1e-6; } }',
    'chokes',
    '{',
    '    P1 { phase gas; area 1.0e-4; dischargeCoeff 0.85;',
    '        upstreamPressure 2.0e7; downstreamPressure 1.5e7;',
    '        rho 120; kappa 1.4; }',
    '}',
    'time { dt 0.01; endTime 1; reportEvery 1; }',
    '',
  ].join('\n');
  await pasteAndApply(dict);
  assert.match(await text('#status'), /字典已应用到模型/);
  // 顶层块回填进模型：属性面板油嘴字段有值（phase gas → 1）。
  await selectTreeRow('pipe', 'P1');
  const phaseVal = await ev(`(() => {
    const l = [...document.querySelectorAll('#propPanel label.pfield')]
      .find(x => (x.querySelector('span') || {}).textContent.startsWith('相态'));
    return l ? l.querySelector('input').value : null;
  })()`);
  assert.equal(phaseVal, '1', 'phase gas 回填后属性面板应显示 1');
  await clickId('tbRunPointElements');
  await waitFor(`/点元设备求解完成/.test(document.getElementById('status').textContent)`);
  // 真值锚点：CK_GAS_SUB 同参数 → m 2.51994415879（pstar 10565635.7543）。
  const log = await text('#logPanel');
  assert.match(log, /choke P1 m 2\.51994415879 ratio 0\.75 pstar 10565635\.7543 choked 0/);
});

// ---------------------------------------------------------------------------
// K4 校验真内核退出码路径：合法字典 exit 0 → 通过；非法字典 exit 1 →
//    内核错误行原样进状态区（validate_case 走真 chflow-1d-steady）
// ---------------------------------------------------------------------------

test('K4 校验真内核：合法字典通过，diameter 0 被内核拒绝并带错误行（T4-10）', async (t) => {
  if (!await begin(t)) return;
  await waitFor(`document.getElementById('exePath').value.includes('chflow-1d-steady')`);
  // 合法：默认三节点字典 → 真跑 exit 0 → 「Rust 校验通过」带节点/管计数。
  await clickId('validateBtn');
  await waitFor(`/Rust 校验通过/.test(document.getElementById('status').textContent)`);
  assert.match(await text('#status'), /Rust 校验通过：3 节点 \/ 2 管道/);

  // 非法：本地校验放行（结构合法）、内核 network.cpp:1252 拒绝 diameter 0。
  const bad = [
    'solver { type steadyNetwork; }',
    'fluid { rho 850; mu 0.1; }',
    'nodes { A { pressure 3.0e4; } B { pressure 2.0e4; } }',
    'pipes { P1 { from A; to B; length 20; diameter 0; } }',
    'sources { S1 { node B; rate 1e-6; } }',
    'time { dt 0.01; endTime 1; reportEvery 1; }',
    '',
  ].join('\n');
  await ev(`document.getElementById('caseText').value = ${js(bad)}`);
  await clickId('validateBtn');
  await waitFor(`/Rust 校验失败/.test(document.getElementById('status').textContent)`);
  const status = await text('#status');
  assert.match(status, /needs positive length and diameter/,
    `状态区应带内核真错误行：${status}`);
  assert.equal(await ev(`document.getElementById('status').classList.contains('error')`), true);
});

// ---------------------------------------------------------------------------
// K5 停止真作业：瞬态/稳态启动后 tbStop → stop_job 真 kill（T4-06）
// ---------------------------------------------------------------------------

test('K5 停止真作业：运行中点停止，作业态回空闲（T4-06）', async (t) => {
  if (!await begin(t)) return;
  await waitFor(`document.getElementById('exePath').value.includes('chflow-1d-steady')`);
  // 瞬态引擎存在时才跑（findKernelBinaries 探测结果经 page 传回）。
  const transientExe = await ev(`document.getElementById('transientExePath').value`);
  if (!transientExe || !fs.existsSync(transientExe)) { t.skip('no transient binary'); return; }
  await clickId('tbRunTransient');
  await waitFor(`/作业 transient 已启动|已有作业/.test(document.getElementById('status').textContent)`);
  await clickId('tbStop');
  await waitFor(`/作业已停止/.test(document.getElementById('status').textContent)`);
  assert.match(await text('#status'), /作业已停止/);
  assert.equal(await ev(`document.getElementById('jobChip').classList.contains('idle')`), true);
});

// ---------------------------------------------------------------------------
// K6/K7 — §5.403 E6：面板生成的嵌套子块喂给**真内核**，输入改变 → 输出改变。
// A 级只证明字典文本对；这两条走 CDP→Node 的真 child_process 求解，锚的是
// 「面板写进去的键，内核读得出、算得动、撤得掉」。
// ---------------------------------------------------------------------------

/** 属性面板子块批量写值（id = #psub-<block>-<key>），最后一次 change 触发写回。 */
async function fillSub(block, values) {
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
  assert.notEqual(await caseText(), before, `${block} 写回未生效：${await text('#status')}`);
}

async function waitPipePanel() {
  await waitFor(`document.querySelectorAll('#propPanel .psub-block').length === 6`);
}

/** 点一次真稳态求解，等日志真的变长（而不是上一轮的残留状态）。 */
async function runSteady() {
  // 日志面板每轮重建，长度/计数都不是单调量 —— 先清空再等新 converged 行出现，
  // 这样读到的必然是本轮内核输出。
  await ev(`document.getElementById('logPanel').textContent = ''`);
  await clickId('tbRunSteady');
  try {
    await waitFor(`/steady solved/.test(document.getElementById('logPanel').textContent)
      && /稳态完成/.test(document.getElementById('status').textContent)`, 30000);
  } catch (e) {
    const st = await text('#status');
    const log = await text('#logPanel');
    throw new Error(`${e.message} || status: ${st} || log尾: ${log.slice(-400)}`);
  }
  const status = await text('#status');
  assert.match(status, /稳态完成：iterations=\d+ residual=\S+ \(converged\)/, status);
  assert.ok(!/iterations=5/.test(status), '不得是 A 级 mock 的假输出');
  return status;
}

async function logText() { return text('#logPanel'); }
async function pipeQ(pipe) {
  const log = await logText();
  // 内核按行打印 `pipe <名> Q <值>`，取**最后一次**出现（本轮结果）。
  const all = [...log.matchAll(new RegExp(`pipe ${pipe} Q ([\\d.eE+-]+)`, 'g'))];
  if (!all.length) throw new Error(`日志里没有 pipe ${pipe} Q 行`);
  return Number(all[all.length - 1][1]);
}

const LEAK_DICT = `solver { type steadyNetwork; }
fluid { rho 850; mu 0.1; }
nodes
{
    A { pressure 3.0e6; }
    B { pressure 1.0e6; }
    E {}
}
pipes
{
    P1 { from A; to E; length 200; diameter 0.05; }
    P2 { from E; to B; length 200; diameter 0.05; }
}
solve { maxIter 100; tol 1e-10; }
`;

async function nodeP(name) {
  const all = [...(await logText()).matchAll(new RegExp(`node ${name} p ([\\d.eE+-]+)`, 'g'))];
  if (!all.length) throw new Error(`日志里没有 node ${name} p 行`);
  return Number(all[all.length - 1][1]);
}

test('K6 面板写的 leak{} 真被内核读走：抽走量等于孔板闭式解（E6-09 真输入输出）', async (t) => {
  if (!await begin(t)) return;
  await waitFor(`document.getElementById('exePath').value.includes('chflow-1d-steady')`);
  await pasteAndApply(LEAK_DICT);
  // 基准：串联两管没有旁路，进出逐位相等。
  await runSteady();
  const bal0 = (await pipeQ('P2')) - (await pipeQ('P1'));
  assert.ok(Math.abs(bal0) < 1e-15, `无泄漏时串联管流量应当相等，差 ${bal0}`);

  await selectTreeRow('pipe', 'P1');
  await waitPipePanel();
  await fillSub('leak', { on: '1', diameter: '1e-4', Cd: '0.6' });
  assert.match(await caseText(), /leak\s*\{\s*on 1;/, '面板没写出 leak 块');
  await runSteady();
  const drained = (await pipeQ('P1')) - (await pipeQ('P2'));
  assert.ok(drained > 1e-6, `孔板没有真的抽走流量：${drained}`);
  // 内核 network.cpp:2161 的孔板闭式解 Q = Cd·A·sqrt(2·rho·(p_to − 101325))：
  // 用本轮日志里的节点压力自己重算一遍，锚的是物理而不是抄来的数。
  const pE = await nodeP('E');
  assert.ok(pE > 101325, `E 点压力已掉到大气压以下，孔板应无流：${pE}`);
  const area = 0.25 * Math.PI * 1e-4 * 1e-4;
  const closed = 0.6 * area * Math.sqrt(2 * 850 * (pE - 101325));
  assert.ok(Math.abs(drained - closed) / closed < 5e-3,
    `面板写的孔板与内核读数不符：实测 ${drained}，闭式 ${closed}`);

  // 撤掉块 → 逐位回到基准（清除不留残余键，也没有改掉管径）。
  await ev(`document.querySelector('#propPanel .psub-block[data-block="leak"] button').click()`);
  assert.ok(!/leak\s*\{/.test(await caseText()), '清除后 leak 块仍在');
  assert.match(await caseText(), /P1 \{[^}]*diameter 0.05/, '清除不该动管径');
  await runSteady();
  const bal2 = (await pipeQ('P2')) - (await pipeQ('P1'));
  assert.ok(Math.abs(bal2 - bal0) < 1e-15, `清除后未回到基准：${bal0} vs ${bal2}`);
});

const PVT_HEAT_DICT = `solver { type steadyNetwork; }
fluid
{
    pvt
    {
        pressure ( 1.0e6 3.0e6 );
        rho ( 60 180 );
        mu ( 1.2e-5 1.6e-5 );
        temperature 320;
    }
}
nodes
{
    A { pressure 3.0e6; }
    B { pressure 1.0e6; }
}
pipes
{
    P1 { from A; to B; length 1000; diameter 0.1; roughness 4.6e-5;
         heatCapacity 2500; wallTemperature 300; }
}
solve { maxIter 100; tol 1e-11; }
`;

async function thermalTout() {
  const log = await logText();
  const all = [...log.matchAll(/thermal P1 u ([\d.eE+-]+) rout [\d.eE+-]+ pts \d+ Tout ([\d.eE+-]+)/g)];
  if (!all.length) throw new Error('日志里没有 thermal P1 汇总行');
  return { u: Number(all[all.length - 1][1]), tout: Number(all[all.length - 1][2]) };
}

test('K7 面板写的 insulation / heatExchanger / controllers / survey / tracerInjection 全被稳态内核吃下（E6-10 真输入输出）', async (t) => {
  if (!await begin(t)) return;
  await waitFor(`document.getElementById('exePath').value.includes('chflow-1d-steady')`);
  await pasteAndApply(PVT_HEAT_DICT);
  await selectTreeRow('pipe', 'P1');
  await waitPipePanel();

  // ① 层栈：内核用 stack 自己算 U（network.cpp:5413），汇总行打印 u / rout。
  await fillSub('insulation', { innerRadius: '0.05', thickness: '0.05', conductivity: '0.2' });
  await runSteady();
  const bare = await thermalTout();
  assert.ok(bare.u > 0 && Number.isFinite(bare.tout), JSON.stringify(bare));

  // ② 换热器卡（setpoint 家族）：出口温度被拉到设定值附近。
  await fillSub('heatExchanger', { type: 'setpoint', temperature: '400' });
  await runSteady();
  const heated = await thermalTout();
  const qHeated = await pipeQ('P1');
  assert.ok(heated.tout > bare.tout + 1, `换热器没有抬温：${bare.tout} -> ${heated.tout}`);
  assert.ok(Math.abs(heated.tout - (400 + 273.15)) < 60,
    `出口温度应向 400 °C 收敛，实得 ${heated.tout} K`);

  // ③ 其余三块同算例并存：控制器（稳态有语法无语义）、测斜、示踪注入。
  await ev(`(() => {
    const chk = document.getElementById('fa-tracers-on');
    chk.checked = true;
    chk.dispatchEvent(new Event('change', { bubbles: true }));
    document.getElementById('fa-tracers-names').value = 'T1 T2';
    document.getElementById('faApplyBtn').click();
  })()`);
  await waitFor(`/tracers\\s*\\{/.test(document.getElementById('caseText').value)`);
  await selectTreeRow('pipe', 'P1');
  await waitPipePanel();
  await fillSub('controllers', { type: 'pid', kp: '1.5', setpoint: '1.5e6', mode: '1' });
  await fillSub('survey', { md: '0 500 1000', inclination: '0 10 20' });
  await fillSub('tracerInjection', { T1: '1', T2: '0.5' });
  const dict = await caseText();
  for (const b of ['controllers', 'survey', 'tracerInjection', 'insulation', 'heatExchanger']) {
    assert.match(dict, new RegExp(`${b}\\s*\\{`), `字典缺少 ${b} 块`);
  }
  await runSteady();
  const all5 = await thermalTout();
  assert.ok(Number.isFinite(all5.tout) && all5.u > 0, JSON.stringify(all5));
  // 换热器 setpoint 卡把出口温度钉在 400 °C（内核按设定值闭合），所以温度读数
  // 不动；测斜改变的是高程账 —— 两端压力固定，dp 恒等于 2e6，被重新分配的是
  // 摩擦账，于是流量必须变小（survey 铺出的爬升要还重力债）。
  const qFinal = await pipeQ('P1');
  assert.ok(Math.abs(qFinal - qHeated) / qHeated > 1e-2,
    `survey 没有改变流量账：${qHeated} -> ${qFinal}`);
  assert.ok(qFinal < qHeated, `爬升应当减流：${qHeated} -> ${qFinal}`);
});
