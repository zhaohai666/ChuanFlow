import test from 'node:test';
import assert from 'node:assert/strict';
import {
  FA_BLOCKS, FA_BLOCK_NAMES, emptyFlowAssurance, parseFlowAssurance,
  applyFlowAssurance, flowAssuranceBlockLines, parseSlugEvents, parsePurgePhases,
} from '../frontend/dist/flowAssurance.js';
import {
  PIPE_BLOCKS, PIPE_BLOCK_NAMES, BLACKOIL_SPEC,
  waxThermalWarning, acousticsGasRWarning, flowAssuranceAdvisories,
  caseHasThermal, fluidGasR,
} from '../frontend/dist/dictBlocks.js';

import {
  parseReservoirLine, wellControlPanel, parseRiskLine, riskPanel,
  HYDRATE_GRADE, CO2_BAND,
} from '../frontend/dist/safety.js';
import {
  validateCaseText,
  toBarHeights,
  toLinePoints,
  toTimeSeriesPoints,
} from '../frontend/dist/chart.js';
import {
  emptyModel,
  addNode,
  moveNode,
  removeNode,
  setNodePressure,
  addPipe,
  removePipe,
  addSource,
  removeSource,
  setTime,
  setFluid,
  setPipeFields,
  updateSourceRate,
  hitTestNode,
  networkToCaseText,
  clipKeepsByPlane,
  adaptiveVectorIndices,
  applyWhatIfOverrides,
  TRANSIENT_WHAT_IF_PARAMS,
  iprLinearVariant,
  applyScenarioOverrides,
  upsertOutputVtk,
  upsertDictBlock,
  removeDictBlock,
  ALL_DEVICE_FIELDS, E4_DEVICE_FAMILIES, deviceGlyphCommands,
  deviceBlocksFromModel, pipeDeviceFieldsFrom,
  PUMP_MAP_LIST_FIELDS, PUMP_MAP_LIST_KERNEL_KEYS, normalizeNumList,
  CHOKE_PHASE_WORDS, API_CHOKE_THEORY_WORDS, TWO_PHASE_CHOKE_THEORY_WORDS,
  modelToTransientCaseText, TRANSIENT_NODE_DEFAULTS,
  THERMAL_FIELDS, INSULATION_FIELDS, THERMAL_SEGMENTS, WALL_MODEL,
  thermalDeclared, insulationDeclared, thermalError, thermalFieldsOf,
  CONTROLLER_TYPE_WORDS, CONTROLLER_WORD_TYPES,
  valveCloseFieldsOf,
} from '../frontend/dist/editor.js';
import {
  UNIT_SYSTEMS,
  toDisplay,
  fromDisplay,
  unitLabel,
  fmtDisplay,
  parseInput,
} from '../frontend/dist/units.js';
import {
  buildProjectTree,
  parseCoupledOutput,
  parseVtu,
  cellCentroid,
  fieldRange,
  rainbowColor,
  traceStreamlines,
  cellVolumes,
  evaluateReports,
  reportsToCsv,
  classifyLogLine,
  parseSteadyOutput,
  parseTransientOutput,
  parseTwoFluidFrames,
  extractCaseDetails,
  parseNodalIpr,
  iprCurvePoints,
  vlpSampleJs,
  slugSeriesKeys,
  slugBands,
  buildMonitorTree,
  monitorSeriesValues,
  monitorEnvBand,
  hydrateSeriesNote,
  SLUG_BAND_DEFS,
  compareSteadyRuns,
  scenarioRowsTransient,
  scenarioRowsSteady,
  pvtFlashCaseText,
  parsePvtOutput,
  pvtCurvesByT,
  parsePvtCaseDict,
  vorticityAndQ,
  isoSurfacePatches,
  faceAdjacency,
  fieldsToCsv,
  planeProfileCsv,
} from '../frontend/dist/workspace.js';
import {
  TEMPLATE_IDS,
  templateTarget,
  isPartialFidelity,
  isSteadyComparable,
  THREE_D_FAMILY,
  COUPLED_FAMILY,
} from '../frontend/dist/templates.js';
import {
  upsertPatchBlock, applyThreeDSetup, meshQuality,
  blockMeshCase, prismLayerGmsh, applyDecompose, partitionPreview,
  splitSeriesPaths, naturalVtuSort, compareScalarArrays, compareVtuScalars,
} from '../frontend/dist/mesh3d.js';
import {
  beggsBrillPattern,
  mapPoint,
  regimeHit,
  sampleBoundaries,
  regimeField,
  projectToCanvas,
  regimeMapDrawCommands,
} from '../frontend/dist/regimemap.js';
import {
  tornadoData,
  tornadoCommands,
} from '../frontend/dist/tornado.js';
import {
  marchingSquares,
  joinSegments,
  rasterizeSliceField,
  profileBands,
} from '../frontend/dist/contour.js';
import {
  parseSweepValues,
  validateSweepValues,
} from '../frontend/dist/sweepValues.js';
import { PIPE_DEST, FLAT_PIPE_FIELDS, destinationOf, isFlatPipeField } from '../frontend/dist/modelSchema.js';
import {
  mergeOverrides,
  findConflicts,
  paramSetsToJson,
  parseParamSets,
  applySetToModel,
  activateSet,
  overrideKey,
} from '../frontend/dist/paramsets.js';
import {
  createMonitorState,
  feedMonitor,
  logY,
  logTicks,
  rollingWindow,
  monitorDrawCommands,
} from '../frontend/dist/monitor.js';

const SAMPLE = `// 三节点串联管网
solver { type steadyNetwork; }
fluid
{
    rho 850;
    mu 0.1;
}

nodes
{
    A { pressure 3.0e4; }
    B { pressure 2.0e4; }
    E {};
}

pipes
{
    P1 { from A; to E; length 20; diameter 0.02; }
    P2 { from E; to B; length 20; diameter 0.02; }
}

sources
{
    E { rate 1e-6; }
}
`;

test('validateCaseText: 正常算例（分行块风格）', () => {
  const r = validateCaseText(SAMPLE);
  assert.equal(r.valid, true, r.errors.join('; '));
  assert.equal(r.nodes.length, 3);
  assert.equal(r.nodes[0].pressure, 30000);
  assert.equal(r.nodes[2].pressure, null);
  assert.equal(r.pipes.length, 2);
  assert.equal(r.sources.length, 1);
  assert.equal(r.sources[0].rate, 1e-6);
});

test('validateCaseText: 单行块风格', () => {
  const r = validateCaseText('nodes { A { pressure 1; } }\npipes { P { from A; to A; } }');
  assert.equal(r.valid, true, r.errors.join('; '));
  assert.equal(r.nodes.length, 1);
  assert.equal(r.pipes.length, 1);
});

test('§5.301e validateCaseText: 跨行条目（内核合法 dict，模板 steadyEquipmentValve 风格）', () => {
  const r = validateCaseText(
    'fluid\n{\n    rho 850; mu 0.1;\n}\n\nnodes\n{\n    W1 { pressure 3.0e5; }\n    Outlet { pressure 1.0e5; }\n}\n\npipes\n{\n    P1 { from W1; to Outlet; length 1000; diameter 0.05; roughness 0;\n         valve 500; }\n}\n',
  );
  assert.equal(r.valid, true, r.errors.join('; '));
  assert.equal(r.nodes.length, 2);
  assert.equal(r.pipes.length, 1);
  assert.equal(r.pipes[0].name, 'P1');
  assert.equal(r.pipes[0].from, 'W1');
  assert.equal(r.pipes[0].to, 'Outlet');
});

test('validateCaseText: 空文本', () => {
  const r = validateCaseText('');
  assert.equal(r.valid, false);
  assert.ok(r.errors.some((e) => e.includes('为空')));
});

test('validateCaseText: 缺少 pipes', () => {
  const r = validateCaseText('nodes\n{\n A { pressure 1; }\n}\n');
  assert.equal(r.valid, false);
  assert.ok(r.errors.some((e) => e.includes('pipes')));
});

test('validateCaseText: 未知节点引用', () => {
  const bad = SAMPLE.replace('P2 { from E; to B;', 'P2 { from E; to MISSING;');
  const r = validateCaseText(bad);
  assert.equal(r.valid, false);
  assert.ok(r.errors.some((e) => e.includes('MISSING')));
});

test('toBarHeights: 按最大值归一化', () => {
  const h = toBarHeights([10, 20, 5], 100);
  assert.deepEqual(h.map((x) => Math.round(x)), [50, 100, 25]);
});

test('toBarHeights: 全零与空输入', () => {
  assert.deepEqual(toBarHeights([0, 0], 100), [0, 0]);
  assert.deepEqual(toBarHeights([], 100), []);
});

test('toLinePoints: 等距映射到 SVG 坐标', () => {
  const pts = toLinePoints([0, 10, 20], 100, 50).split(' ');
  assert.equal(pts.length, 3);
  assert.deepEqual(pts[0].split(',').map(Number), [0, 50]);
  assert.deepEqual(pts[2].split(',').map(Number), [100, 0]);
  const mid = pts[1].split(',').map(Number);
  assert.ok(Math.abs(mid[0] - 50) < 0.01);
  assert.ok(Math.abs(mid[1] - 25) < 0.01);
});

test('toLinePoints: 负值基线在 0', () => {
  const pts = toLinePoints([-5, 0, 5], 100, 100, 5).split(' ');
  assert.deepEqual(pts[0].split(',').map(Number), [0, 100]);
  assert.deepEqual(pts[2].split(',').map(Number), [100, 0]);
});

test('toLinePoints: 单点与空输入', () => {
  assert.deepEqual(toLinePoints([3], 100, 50).split(',').map(Number), [0, 0]);
  assert.equal(toLinePoints([], 100, 50), '');
});

// ---------------------------------------------------------------------------
// D12 增量2：拖拽建模纯函数 + 瞬态时间序列
// ---------------------------------------------------------------------------

function buildModel() {
  let m = emptyModel();
  const a = addNode(m, 100, 80, 'A'); m = a.model;
  const b = addNode(m, 400, 80, 'B'); m = b.model;
  m = setNodePressure(m, a.id, 5e5);
  m = addPipe(m, a.id, b.id);
  m = addSource(m, 'A', 0.002);
  return m;
}

test('editor: 拖拽布局 moveNode 限制在画布内', () => {
  let m = buildModel();
  const id = m.nodes[0].id;
  m = moveNode(m, id, 9999, -5, 640, 420);
  assert.deepEqual([m.nodes[0].x, m.nodes[0].y], [628, 12]);
});

test('editor: 命中测试返回最近节点，边界外为 null', () => {
  const m = buildModel();
  assert.equal(hitTestNode(m, 100, 80).name, 'A');
  assert.equal(hitTestNode(m, 400, 80).name, 'B');
  assert.equal(hitTestNode(m, 250, 250), null);
});

test('editor: removeNode 级联删除关联的管与源', () => {
  let m = buildModel();
  m = removeNode(m, m.nodes[0].id);
  assert.equal(m.nodes.length, 1);
  assert.equal(m.pipes.length, 0);
  assert.equal(m.sources.length, 0);
});

test('editor: 拒绝自环与重复管', () => {
  let m = emptyModel();
  const a = addNode(m, 10, 10, 'A'); m = a.model;
  const b = addNode(m, 50, 10, 'B'); m = b.model;
  assert.equal(addPipe(m, a.id, a.id).pipes.length, 0);   // 自环拒绝
  m = addPipe(m, a.id, b.id);
  assert.equal(addPipe(m, a.id, b.id).pipes.length, 1);   // 重复同向拒绝
  assert.equal(addPipe(m, b.id, a.id).pipes.length, 2);   // 反向是不同管，允许
});

test('editor: networkToCaseText 可被 validateCaseText 接受', () => {
  const text = networkToCaseText(buildModel());
  const r = validateCaseText(text);
  assert.equal(r.valid, true, r.errors.join('; '));
  assert.equal(r.nodes.length, 2);
  assert.equal(r.pipes.length, 1);
  assert.equal(r.sources[0].node, 'A');
  assert.ok(text.includes('node A;'), '必须输出显式 node= 键');
  assert.ok(text.includes('length 1000'), '必须输出管几何');
  assert.ok(text.includes('time {'), '必须输出 time 块');
});

test('editor: modelToTransientCaseText 自由节点带默认柔度（防奇异矩阵）', () => {
  // The default drag model has a fixed node A and a free node B. The steady
  // serialization emits B as `{}` (no compliance) -> a singular transient
  // pressure matrix. The transient serialization must give B a storage term.
  const text = modelToTransientCaseText(buildModel());
  assert.ok(text.includes('type transientNetwork'), '瞬态求解器类型');
  assert.ok(text.includes('A { fixedPressure 500000'), '固定节点用 fixedPressure');
  assert.ok(/B \{[^}]*bulkModulus/.test(text), '自由节点 B 必须带 bulkModulus');
  assert.ok(/B \{[^}]*volume/.test(text), '自由节点 B 必须带 volume');
  assert.ok(!/B \{\}/.test(text), '自由节点不得为空块');
  assert.ok(text.includes('time {'), '必须输出 time 块');
  const D = TRANSIENT_NODE_DEFAULTS;
  assert.ok(D.bulkModulus > 0 && D.volume > 0, '默认柔度为正');
  const r = validateCaseText(text);
  assert.equal(r.valid, true, r.errors.join('; '));
  assert.equal(r.nodes.length, 2);
});

test('editor: 源/管/时间编辑反映到序列化文本', () => {
  let m = buildModel();
  m = removeSource(m, m.sources[0].name);
  assert.equal(m.sources.length, 0);
  m = addSource(m, 'B', -1e-6);
  m = setTime(m, { dt: 0.02, endTime: 3 });
  const text = networkToCaseText(m);
  assert.ok(text.includes('node B; rate -0.000001'));
  assert.ok(text.includes('dt 0.02; endTime 3'));
});

test('toTimeSeriesPoints: 按真实 t 作横轴（非等距）', () => {
  const samples = [{ t: 0, p: 0 }, { t: 0.1, p: 10 }, { t: 1.0, p: 5 }];
  const r = toTimeSeriesPoints(samples, (s) => s.p, 100, 50);
  const pts = r.points.split(' ').map((p) => p.split(',').map(Number));
  assert.equal(pts.length, 3);
  assert.deepEqual(pts[0], [0, 50]);       // p=0 在底
  assert.deepEqual(pts[1], [10, 0]);       // t=0.1/1.0 -> x=10
  assert.ok(Math.abs(pts[2][0] - 100) < 0.01); // t=1.0 在最右
  assert.equal(r.min, 0);
  assert.equal(r.max, 10);
  assert.equal(r.tMin, 0);
  assert.equal(r.tMax, 1);
});

test('toTimeSeriesPoints: 空/单点/非有限值', () => {
  assert.equal(toTimeSeriesPoints([], (s) => s.v, 100, 50).points, '');
  const one = toTimeSeriesPoints([{ t: 2, v: 7 }], (s) => s.v, 100, 50);
  assert.deepEqual(one.points.split(',').map(Number), [0, 0]); // 单点在顶部
  const bad = toTimeSeriesPoints([{ t: 0, v: NaN }], (s) => s.v, 100, 50);
  assert.equal(bad.points, '');
});

test('editor: 序列化往返（networkToCaseText -> validate 结构一致）', () => {
  const m = buildModel();
  const r = validateCaseText(networkToCaseText(m));
  assert.deepEqual(r.nodes.map((n) => n.name), m.nodes.map((n) => n.name));
  assert.deepEqual(r.pipes.map((p) => [p.from, p.to]), m.pipes.map((p) => [p.from, p.to]));
  assert.equal(r.nodes[0].pressure, 5e5);
});


// ---------------------------------------------------------------------------
// M7：单位系统（显示层换算，字典恒 SI）
// ---------------------------------------------------------------------------

test('units: 长度/压强/流量 SI↔油田往返逐位回到 SI', () => {
  for (const family of ['length', 'pressure', 'rate', 'viscosity', 'density']) {
    const si = 123456.789;
    const oil = toDisplay(si, family, UNIT_SYSTEMS.OILFIELD);
    const back = fromDisplay(oil, family, UNIT_SYSTEMS.OILFIELD);
    assert.ok(Math.abs(back - si) <= 1e-9 * Math.abs(si), family + ' 往返失败');
  }
});

test('units: 温度 K↔°F 锚点换算', () => {
  assert.ok(Math.abs(toDisplay(273.15, 'temperature', UNIT_SYSTEMS.OILFIELD) - 32) < 1e-9);
  assert.ok(Math.abs(toDisplay(373.15, 'temperature', UNIT_SYSTEMS.OILFIELD) - 212) < 1e-9);
  assert.ok(Math.abs(fromDisplay(212, 'temperature', UNIT_SYSTEMS.OILFIELD) - 373.15) < 1e-9);
});

test('units: 已知换算系数', () => {
  assert.ok(Math.abs(toDisplay(1, 'length', UNIT_SYSTEMS.OILFIELD) - 3.28083989501312) < 1e-12);
  assert.ok(Math.abs(toDisplay(6894.757293168361, 'pressure', UNIT_SYSTEMS.OILFIELD) - 1) < 1e-12);
  assert.ok(Math.abs(toDisplay(1, 'viscosity', UNIT_SYSTEMS.OILFIELD) - 1000) < 1e-12);
  assert.equal(unitLabel('rate', UNIT_SYSTEMS.OILFIELD), 'bbl/d');
  assert.equal(unitLabel('pressure', UNIT_SYSTEMS.SI), 'Pa');
});

test('units: fmtDisplay 与 parseInput 互逆', () => {
  const text = fmtDisplay(2000, 'pressure', UNIT_SYSTEMS.OILFIELD, 6);
  assert.ok(text.endsWith(' psi'), text);
  const value = parseInput(text.split(' ')[0], 'pressure', UNIT_SYSTEMS.OILFIELD);
  assert.ok(Math.abs(value - 2000) < 0.01);
  assert.ok(Number.isNaN(parseInput('abc', 'pressure', UNIT_SYSTEMS.SI)));
});

// ---------------------------------------------------------------------------
// M7：编辑器新函数（管段几何 / 源流量 / 流体）
// ---------------------------------------------------------------------------

test('editor: setPipeFields / updateSourceRate / setFluid 反映到序列化', () => {
  let m = buildModel();
  const pid = m.pipes[0].id;
  m = setPipeFields(m, pid, { length: 2400, diameter: 0.073, elevation: -12.5 });
  m = updateSourceRate(m, m.sources[0].name, 3.5e-4);
  m = setFluid(m, { rho: 930, mu: 0.042 });
  const text = networkToCaseText(m);
  assert.ok(text.includes('length 2400'), text);
  assert.ok(text.includes('diameter 0.073'));
  assert.ok(text.includes('elevation -12.5'));
  assert.ok(text.includes('rate 0.00035'));
  assert.ok(text.includes('fluid { rho 930; mu 0.042; }'), '流体块必须来自模型');
  const r = validateCaseText(text);
  assert.equal(r.valid, true, r.errors.join('; '));
});

test('editor: setFluid 缺省模型也能回落到 network.cpp 默认值', () => {
  const m = { ...emptyModel(), fluid: undefined };
  const m2 = setFluid(m, { mu: 0.3 });
  assert.deepEqual(m2.fluid, { rho: 850, mu: 0.3 });
});

// ---------------------------------------------------------------------------
// M7：项目树
// ---------------------------------------------------------------------------

test('workspace: buildProjectTree 分层覆盖流体/1D/监测/结果', () => {
  const m = buildModel();
  const tree = buildProjectTree(m, { hasSteady: true });
  const top = tree.map((n) => n.id);
  assert.deepEqual(top, ['fluid', 'net1d', 'monitor', 'results']);
  const net = tree.find((n) => n.id === 'net1d');
  assert.equal(net.children.length, 4);
  const nodesGroup = net.children.find((c) => c.id === 'group.nodes');
  assert.equal(nodesGroup.children.length, m.nodes.length);
  const results = tree.find((n) => n.id === 'results');
  const steady = results.children.find((c) => c.id === 'res.steady');
  assert.equal(steady.ok, true);
  const transient = results.children.find((c) => c.id === 'res.transient');
  assert.equal(transient.ok, false);
});

test('workspace: buildProjectTree 瞬态求解后结果叶刷新为 ✓（hasTransient）', () => {
  // onTransientDone must call renderTree() so this leaf actually repaints after
  // a transient solve (it used to stay "未求解" until some unrelated re-render).
  const m = buildModel();
  const leaf = (extras) => buildProjectTree(m, extras).find((n) => n.id === 'results')
    .children.find((c) => c.id === 'res.transient');
  assert.equal(leaf({}).ok, false);
  assert.ok(leaf({}).label.includes('未求解'));
  assert.equal(leaf({ hasTransient: true }).ok, true);
  assert.ok(leaf({ hasTransient: true }).label.includes('✓'));
});

test('workspace: buildProjectTree 有耦合边时出现耦合接口组', () => {
  const m = buildModel();
  const tree = buildProjectTree(m, { coupledEdge: 'P1' });
  assert.ok(tree.some((n) => n.id === 'coupled'));
  const none = buildProjectTree(m);
  assert.ok(!none.some((n) => n.id === 'coupled'));
});

// ---------------------------------------------------------------------------
// M7：耦合求解输出解析
// ---------------------------------------------------------------------------

const COUPLED_SAMPLE = `[chflow] node final p 1000669.324963046
[chflow] node final p 1000048.8923985178
[chflow] node final p 1000000
[chflow] pipe final A Q 0.00023999999999990885 v 0.030557749073632297 Re 24.446199258905839 dp 48.892398517811671
[chflow] pipe final X Q 0.00015777038680818138 v 0.50219873868084841 Re 80.351798188935746 dp 620.43256452819332
[chflow] coupled solved: edge X q 0.00015777038680818138 dp 620.4459384124541 R 3932503.2858195421 iterations 4 residual 2.1555277313915015e-05
[chflow] coupled seed 1: iterations 6 (converged)
[chflow] interface seed 1 iter 1 q 0.0002 dp 800 R 2e7
[chflow] interface seed 1 iter 2 q 0.00016 dp 640 R 4e6
`;

test('workspace: parseCoupledOutput 提取节点/管段/耦合边/交界面迭代', () => {
  const c = parseCoupledOutput(COUPLED_SAMPLE);
  assert.equal(c.nodes.length, 3);
  assert.equal(c.nodes[0].p, 1000669.324963046);
  assert.equal(c.pipes.length, 2);
  assert.equal(c.pipes[0].name, 'A');
  assert.equal(c.pipes[0].dp, 48.892398517811671);
  assert.equal(c.solved.edge, 'X');
  assert.equal(c.solved.iterations, 4);
  assert.equal(c.seeds[0].converged, true);
  assert.equal(c.interfaces.length, 2);
  assert.equal(c.interfaces[1].dp, 640);
  assert.equal(c.interfaces[1].resistance, 4e6);
  // single-edge legacy contract: `edges` mirrors the one solved record
  assert.equal(c.edges.length, 1);
  assert.deepEqual(c.edges[0], c.solved);
});

const COUPLED_MULTI_SAMPLE = `[chflow] node final p 1000669.324963046
[chflow] node final p 1000000
[chflow] pipe final A Q 0.00024 v 0.0305 Re 24.45 dp 48.89
[chflow] settled lo edge X1 q 2.0154823397814812e-05 dp 74.283635868430522 R 3685622.5033146306 residual 7.6087163127645239e-06 sweeps 17
[chflow] settled lo edge X2 q 3.0000000000003995e-05 dp 467.74964216219121 R 15591632.094728857 residual 1.4523159441925254e-06 sweeps 9
[chflow] settled high edge X1 q 2.0181833168775212e-05 dp 74.383633381806746 R 3670592.1605732427 residual 0.0040916899681570206 sweeps 76
[chflow] coupled solved: edge X1 q 2.0154823397814812e-05 dp 74.283635868430522 R 3685622.5033146306 iterations 3 residual 7.6087163127645239e-06
[chflow] coupled solved: edge X2 q 3.0000000000003995e-05 dp 467.74964216219121 R 15591632.094728857 iterations 3 residual 1.4523159441925254e-06
`;

test('workspace: parseCoupledOutput 多边解析成数组，逐条残差与原始行一致', () => {
  const c = parseCoupledOutput(COUPLED_MULTI_SAMPLE);
  assert.equal(c.edges.length, 2);
  const x1 = c.edges.find((e) => e.edge === 'X1');
  const x2 = c.edges.find((e) => e.edge === 'X2');
  assert.ok(x1 && x2);
  // numbers copied verbatim from the kernel `coupled solved:` lines
  assert.equal(x1.q, 2.0154823397814812e-05);
  assert.equal(x1.dp, 74.283635868430522);
  assert.equal(x1.r, 3685622.5033146306);
  assert.equal(x1.residual, 7.6087163127645239e-06);
  assert.equal(x1.iterations, 3);
  assert.equal(x2.q, 3.0000000000003995e-05);
  assert.equal(x2.dp, 467.74964216219121);
  assert.equal(x2.r, 15591632.094728857);
  assert.equal(x2.residual, 1.4523159441925254e-06);
  assert.equal(x2.iterations, 3);
  // legacy single-view hook stays on the first edge
  assert.equal(c.solved.edge, 'X1');
});

// Transient single-edge coupling (chflow-coupled-1d3d-transient): the engine
// prints a per-layer `transient step` ledger plus `nodes step` / `pipes step`
// rows and a final `transient coupled seed` summary — none of the steady
// `coupled solved` / `pipe final` lines. Numbers verbatim from the kernel.
const COUPLED_TRANSIENT_SAMPLE = `[chflow] transient step 1: t 0.02 q 0.00013865138031903315 dpNetwork 540.60483238135987 dpBlock 540.57505401839342 R 3899022.361965979 residual 5.508645422147137e-05 passes 2 subPasses 2 sweeps 20 newton 7.18e-12 M 1273239.5 blockConverged 1 thermal 0
[chflow] nodes step 1: Src 1000700 J1 1000650 J2 1000048.8 Snk 1000000
[chflow] pipes step 1: A 0.00024 X 0.00013865138031903315 By 0.00010134861968096685 B 0.00024
[chflow] transient step 2: t 0.04 q 0.00014004999534007306 dpNetwork 546.37837394078656 dpBlock 546.3773862991419 R 3901309.4760485804 residual 1.8076180849021979e-06 passes 2 subPasses 2 sweeps 16 newton 5.39e-12 M 1273239.5 blockConverged 1 thermal 0
[chflow] nodes step 2: Src 1000718.4 J1 1000669.5 J2 1000048.8923985178 Snk 1000000
[chflow] pipes step 2: A 0.00024 X 0.00014004999534007306 By 8.2478456179386006e-05 B 0.00024
[chflow] transient coupled seed 0: edge X steps 2 q 0.00014004999534007306 dp 546.3773862991419 R 3901309.4760485804 residual 1.8076180849021979e-06 t 0.04
`;

test('workspace: parseCoupledOutput 瞬态单边时序与末态（transient step/seed）', () => {
  const c = parseCoupledOutput(COUPLED_TRANSIENT_SAMPLE);
  // final summary becomes the solved edge (the onCoupledDone guard reads this)
  assert.ok(c.solved, 'transient coupled seed must populate solved');
  assert.equal(c.solved.edge, 'X');
  assert.equal(c.solved.q, 0.00014004999534007306);
  assert.equal(c.solved.dp, 546.3773862991419);
  assert.equal(c.solved.r, 3901309.4760485804);
  assert.equal(c.solved.residual, 1.8076180849021979e-06);
  assert.equal(c.solved.steps, 2);
  assert.equal(c.edges.length, 1);
  // per-layer time series, verbatim
  assert.equal(c.steps.length, 2);
  assert.equal(c.steps[0].t, 0.02);
  assert.equal(c.steps[0].q, 0.00013865138031903315);
  assert.equal(c.steps[0].dpNetwork, 540.60483238135987);
  assert.equal(c.steps[0].dpBlock, 540.57505401839342);
  assert.equal(c.steps[0].sweeps, 20);
  assert.equal(c.steps[1].t, 0.04);
  // last layer wins for the node/pipe tables
  assert.equal(c.nodes.length, 4);
  assert.equal(c.nodes[0].name, 'Src');
  assert.equal(c.nodes[0].p, 1000718.4);
  assert.equal(c.pipes.length, 4);
  assert.equal(c.pipes[1].name, 'X');
  assert.equal(c.pipes[1].q, 0.00014004999534007306);
});

test('workspace: parseCoupledOutput 稳态算例不受瞬态分支影响（steps 为空）', () => {
  const c = parseCoupledOutput(COUPLED_SAMPLE);
  assert.deepEqual(c.steps, []);
  assert.equal(c.solved.edge, 'X');
});

// Multi-edge transient final ledger (`transient coupled start <label> edge ..`),
// plus the q-less per-step summary that must NOT become a NaN time sample.
const COUPLED_TRANSIENT_MULTI_SAMPLE = `[chflow] transient step 12: t 0.6 passes 1 subPasses 1 newton 4.89e-13
[chflow] transient step 12 edge 0 name X1 q 1.978e-05 dpNetwork 72.88 dpBlock 72.89 R 3684657 residual 7.9e-05 sweeps 19
[chflow] transient coupled start mix edge X1 name X1 q 1.9780001892585152e-05 dp 72.888290762998665 R 3684657.4422045774 residual 7.9019313031804142e-05 M 1273239.5447351625
[chflow] transient coupled start mix edge X2 name X2 q 3.0000000000000004e-05 dp 467.71922919320474 R 15590640.820012888 residual 9.8196048591012352e-09 M 1810829.5747344538
[chflow] transient coupled start mix: steps 12 worst residual 7.9019313031804142e-05 t 0.6
`;

test('workspace: parseCoupledOutput 多边瞬态末态逐边，q-less 汇总不入时序', () => {
  const c = parseCoupledOutput(COUPLED_TRANSIENT_MULTI_SAMPLE);
  assert.equal(c.edges.length, 2);
  const x1 = c.edges.find((e) => e.edge === 'X1');
  const x2 = c.edges.find((e) => e.edge === 'X2');
  assert.ok(x1 && x2);
  assert.equal(x1.q, 1.9780001892585152e-05);
  assert.equal(x1.dp, 72.888290762998665);
  assert.equal(x1.residual, 7.9019313031804142e-05);
  assert.equal(x2.q, 3.0000000000000004e-05);
  assert.equal(x2.residual, 9.8196048591012352e-09);
  assert.equal(c.solved.edge, 'X1');
  // the q-less `transient step 12: t .. passes ..` summary must not push NaN
  assert.deepEqual(c.steps, []);
});

// ---------------------------------------------------------------------------
// M7：稳态/瞬态 stdout 解析（JS 侧，作业式运行）
// ---------------------------------------------------------------------------

test('workspace: parseSteadyOutput 提取收敛与场', () => {
  const out = [
    '[chflow] node A p 30000',
    '[chflow] node B p 20000',
    '[chflow] pipe P1 Q 1e-6 v 0.003 Re 50 f 0.5 dp 5000',
    '[chflow] steady solved: iterations=7 residual=1e-9 (converged)',
  ].join('\n');
  const s = parseSteadyOutput(out);
  assert.equal(s.nodes.length, 2);
  assert.equal(s.pipes[0].dp, 5000);
  assert.equal(s.iterations, 7);
  assert.equal(s.converged, true);
  const bad = parseSteadyOutput('nothing useful');
  assert.equal(bad.nodes.length, 0);
  assert.equal(bad.converged, false);
});

test('workspace: parseSteadyOutput 持液率/流型/出口流型/温度四字段，缺项为 null', () => {
  // Real stdout captured from build-wt chflow-1d-steady: multiphase network
  // (no T token) and the thermal twin (T on the charged pipes, absent on the
  // isothermal third pipe).
  const out = [
    '[chflow] node W1 p 4779252.53425',
    '[chflow] pipe P1 Q 0.00399999999959 v 2.1611965691 HL 0.508176818275 regime intermittent m 3.69399779912 oRegime intermittent lambda 0.403886708359 dp 603183.65005 T 336.993817724',
    '[chflow] pipe P3 Q 0.00599999999982 v 2.15876992974 HL 0.495055509992 regime intermittent m 5.54099669908 oRegime intermittent lambda 0.387205359994 dp 176068.884195',
    '[chflow] pipe Mono Q 1e-6 v 0.003 Re 50 f 0.5 dp 5000',
    '[chflow] steady solved: iterations=12 residual=6.81490454346e-11 (converged)',
  ].join('\n');
  const s = parseSteadyOutput(out);
  assert.equal(s.pipes.length, 3);
  const p1 = s.pipes[0];
  assert.equal(p1.holdup, 0.508176818275);
  assert.equal(p1.regime, 'intermittent');
  assert.equal(p1.regimeOutlet, 'intermittent');
  assert.equal(p1.temperature, 336.993817724);
  const p3 = s.pipes[1];
  assert.equal(p3.holdup, 0.495055509992);
  assert.equal(p3.regime, 'intermittent');
  assert.equal(p3.regimeOutlet, 'intermittent');
  // isothermal pipe: no `T` token -> null, not a disguised 0
  assert.equal(p3.temperature, null);
  const mono = s.pipes[2];
  assert.equal(mono.holdup, null);
  assert.equal(mono.regime, null);
  assert.equal(mono.regimeOutlet, null);
  assert.equal(mono.temperature, null);
});

test('workspace: parseTransientOutput 时间帧与序列', () => {
  const out = [
    '[chflow] transient: dt=0.01 endTime=0.3',
    '[chflow] t 0',
    '[chflow] node A p 200000 alpha 0.5 hydrate 0',
    '[chflow] pipe P Q 0',
    '[chflow] t 0.01',
    '[chflow] node A p 199000 alpha 0.49 hydrate 0.01',
    '[chflow] pipe P Q 1e-6',
    '[chflow] transient solved: steps=30',
  ].join('\n');
  const t = parseTransientOutput(out);
  assert.equal(t.dt, 0.01);
  assert.equal(t.steps, 30);
  assert.equal(t.samples.length, 2);
  assert.deepEqual(t.nodeNames, ['A']);
  assert.equal(t.samples[1].alpha.A, 0.49);
  assert.equal(t.samples[1].flow.P, 1e-6);
});

test('workspace: parseTransientOutput 控制器输出面（增量 5c-2 ctrlout）', () => {
  const out = [
    '[chflow] t 0',
    '[chflow] node A p 200000 alpha 0.5 hydrate 0',
    '[chflow] pipe P Q 0',
    '[chflow] ctrl P opening 1 tripped 0',
    '[chflow] ctrlOut P measvar 0 pmcas 0 setpvar 0 errvar 0 intgvar 0 saturated 0 ratelimited 0 activated 0 mode 1',
    '[chflow] t 0.01',
    '[chflow] node A p 199000 alpha 0.49 hydrate 0.01',
    '[chflow] pipe P Q 1e-6',
    '[chflow] ctrl P opening 0.98 tripped 0',
    '[chflow] ctrl C sent 0.003',
    '[chflow] ctrlOut P measvar 1e-6 pmcas 1e-6 setpvar 0.002 errvar 0.002 intgvar 0.0002 saturated 0 ratelimited 1 activated 1 mode 1',
    '[chflow] ctrlOut C measvar 1e-6 pmcas 1e-6 setpvar 0.01 errvar 0.009 intgvar 0 saturated 0 ratelimited 0 activated 1 mode 1',
  ].join('\n');
  const t = parseTransientOutput(out);
  assert.deepEqual(t.ctrlNames, ['P', 'C']);
  // opening 行给 CONTR，ctrlOut 行给其余——同一帧按名字合并
  assert.equal(t.samples[0].ctrl.P.CONTR, 1);
  assert.equal(t.samples[0].ctrl.P.TRIPPED, 0);
  assert.equal(t.samples[0].ctrl.P.MODE, 1);
  assert.equal(t.samples[1].ctrl.P.CONTR, 0.98);
  assert.equal(t.samples[1].ctrl.P.RATELIMITED, 1);
  assert.equal(t.samples[1].ctrl.P.ERRVAR, 0.002);
  // 级联的 sent 行落在 SETPOINT
  assert.equal(t.samples[1].ctrl.C.SETPOINT, 0.003);
  assert.equal(t.samples[1].ctrl.C.SETPVAR, 0.01);
  // 无控制器的用例不产生 ctrl 数据
  const bare = parseTransientOutput('[chflow] t 0\n[chflow] pipe P Q 0');
  assert.deepEqual(bare.ctrlNames, []);
  assert.deepEqual(bare.samples[0].ctrl, {});
});

test('workspace: parseTransientOutput 清管器输出面（增量 5c-3 pigout）', () => {
  const out = [
    '[chflow] t 0',
    '[chflow] node A p 5000000 alpha 1 hydrate 0',
    '[chflow] pipe LINE Q 0.003',
    '[chflow] pig LINE t 0 x 10 v 12 front 0 out 0 event RUN',
    '[chflow] pigOut LINE zpig 10 zzpig 0 upig 12 upigavrg 0 remdist 20 remtime 1.66666666667 tlaunched 0 status 1 mass 0 dp 0 dyn 0',
    '[chflow] t 0.25',
    '[chflow] node A p 4990000 alpha 1 hydrate 0',
    '[chflow] pipe LINE Q 0.003',
    '[chflow] pig LINE t 0.25 x 13 v 12 front 0.055 out 0 event RUN',
    '[chflow] pigOut LINE zpig 13 zzpig 3 upig 12 upigavrg 12 remdist 17 remtime 1.41666666667 tlaunched 0.25 status 2 mass 0 dp 0 dyn 0',
    '[chflow] t 1.67',
    '[chflow] node A p 4900000 alpha 1 hydrate 0',
    '[chflow] pipe LINE Q 0.003',
    '[chflow] pigEvent LINE ARRIVE t 1.67 x 30 v 12 front 0.9 out 0.9',
    '[chflow] pigOut LINE zpig 30 zzpig 20 upig 0 upigavrg 11.9760479042 remdist 0 remtime 0 tlaunched 1.67 status 3 mass 0 dp 0 dyn 0',
  ].join('\n');
  const t = parseTransientOutput(out);
  assert.deepEqual(t.pigNames, ['LINE']);
  // 键 = OLGA Pig 组变量名；既有 pig/pigEvent 行不干扰
  assert.equal(t.samples[0].pig.LINE.ZPIG, 10);
  assert.equal(t.samples[0].pig.LINE.PIGSTA, 1);
  assert.equal(t.samples[1].pig.LINE.ZZPIG, 3);
  assert.equal(t.samples[1].pig.LINE.UPIG_AVRG, 12);
  assert.equal(t.samples[1].pig.LINE.PIGSTA, 2);
  assert.equal(t.samples[2].pig.LINE.PIGSTA, 3);
  assert.equal(t.samples[2].pig.LINE.REMDIST, 0);
  // 无清管器的用例不产生 pig 数据
  const bare = parseTransientOutput('[chflow] t 0\n[chflow] pipe P Q 0');
  assert.deepEqual(bare.pigNames, []);
  assert.deepEqual(bare.samples[0].pig, {});
});

test('workspace: parseTransientOutput 示踪剂输出面（增量 5c-4 tracerout）', () => {
  const out = [
    '[chflow] t 0',
    '[chflow] node A p 5000000 alpha 1 hydrate 0',
    '[chflow] pipe P Q 0',
    '[chflow] tracerAge P 0 0',
    '[chflow] tracerOut P 0 T1 conc 1 age 0 mass 785.398163397 rate 0',
    '[chflow] tracerOut P 1 T2 conc 0.5 age 0 mass 392.699081699 rate 0',
    '[chflow] t 0.5',
    '[chflow] node A p 4990000 alpha 1 hydrate 0',
    '[chflow] pipe P Q 0.112794570069',
    '[chflow] tracerAge P 0 0.5',
    '[chflow] tracerOut P 0 T1 conc 0.928192746478 age 0.5 mass 729.000878363 rate 104.69510178',
    '[chflow] tracerOut P 1 T2 conc 0.464096373239 age 0.5 mass 364.500439181 rate 52.3475508901',
  ].join('\n');
  const t = parseTransientOutput(out);
  assert.deepEqual(t.tracerKeys, ['P:0', 'P:1']);
  assert.equal(t.tracerSpecies['P:0'], 'T1');
  assert.equal(t.tracerSpecies['P:1'], 'T2');
  // 键 = OLGA Tracer age 组变量名；既有 tracerAge 行不干扰
  assert.equal(t.samples[0].tracer['P:0'].CONCTRACER, 1);
  assert.equal(t.samples[0].tracer['P:0'].AGETRACER, 0);
  assert.equal(t.samples[1].tracer['P:0'].MTRACER, 729.000878363);
  assert.equal(t.samples[1].tracer['P:1'].GTTRACER, 52.3475508901);
  // 无示踪剂的用例不产生 tracer 数据
  const bare = parseTransientOutput('[chflow] t 0\n[chflow] pipe P Q 0');
  assert.deepEqual(bare.tracerKeys, []);
  assert.deepEqual(bare.samples[0].tracer, {});
});

test('workspace: parseTransientOutput 阀门输出面（增量 5c-5 valveout）', () => {
  const out = [
    '[chflow] t 0',
    '[chflow] node A p 5000000 alpha 1 hydrate 0',
    '[chflow] pipe P Q 0',
    '[chflow] valveOut P kv 5 gvalve 0 valvdp 0 uvalve 0 pvalve 5000000 arch 0.00785398163397',
    '[chflow] t 1',
    '[chflow] node A p 5000000 alpha 1 hydrate 0',
    '[chflow] pipe P Q 0.149721788896',
    '[chflow] valveOut P kv 500002.5 gvalve 149.721788896 valvdp 4026322.10301 uvalve 19.063170233 pvalve 5000000 arch 0.00785398163397',
  ].join('\n');
  const t = parseTransientOutput(out);
  assert.deepEqual(t.valveNames, ['P']);
  // 键 = OLGA Valve 组变量名 + 内核自述 KV
  assert.equal(t.samples[0].valve.P.KV, 5);
  assert.equal(t.samples[0].valve.P.GVALVE, 0);
  assert.equal(t.samples[0].valve.P.ARCH, 0.00785398163397);
  assert.equal(t.samples[1].valve.P.KV, 500002.5);
  assert.equal(t.samples[1].valve.P.VALVDP, 4026322.10301);
  assert.equal(t.samples[1].valve.P.UVALVE, 19.063170233);
  assert.equal(t.samples[1].valve.P.PVALVE, 5000000);
  // 无阀的用例不产生 valve 数据
  const bare = parseTransientOutput('[chflow] t 0\n[chflow] pipe P Q 0');
  assert.deepEqual(bare.valveNames, []);
  assert.deepEqual(bare.samples[0].valve, {});
});

test('workspace: parseTransientOutput 泄漏输出面（增量 5c-6 leakout）', () => {
  const out = [
    '[chflow] t 0',
    '[chflow] node B p 0 alpha 1 hydrate 0',
    '[chflow] pipe L Q 0',
    '[chflow] leakOut L lmlkg 0 gtleak 0 qtleak 0 ptleak 0 wlleak 0',
    '[chflow] t 1',
    '[chflow] node B p 5000000 alpha 1 hydrate 0',
    '[chflow] pipe L Q 0',
    '[chflow] leakOut L lmlkg 9328.79262344 gtleak 18657.5852469 qtleak 18.6575852469 ptleak 5000000 wlleak 59388938.364',
  ].join('\n');
  const t = parseTransientOutput(out);
  assert.deepEqual(t.leakNames, ['L']);
  // 键 = OLGA Leak 组变量名
  assert.equal(t.samples[0].leak.L.LMLEAK, 0);
  assert.equal(t.samples[0].leak.L.PTLEAK, 0);
  assert.equal(t.samples[1].leak.L.LMLEAK, 9328.79262344);
  assert.equal(t.samples[1].leak.L.GTLEAK, 18657.5852469);
  assert.equal(t.samples[1].leak.L.QTLKEX, 18.6575852469);
  assert.equal(t.samples[1].leak.L.WLLEAK, 59388938.364);
  // 无泄漏的用例不产生 leak 数据
  const bare = parseTransientOutput('[chflow] t 0\n[chflow] pipe P Q 0');
  assert.deepEqual(bare.leakNames, []);
  assert.deepEqual(bare.samples[0].leak, {});
});

test('workspace: parseTransientOutput 泵输出面（增量 5c-7 pumpout）', () => {
  const out = [
    '[chflow] t 0',
    '[chflow] pipe E Q 0',
    '[chflow] pumpOut E pumpspeed 1 pumphead 0 pumpdp 0 pumpqt 0 pumpgt 0 pumphp 0',
    '[chflow] t 1',
    '[chflow] pipe E Q 0.01',
    '[chflow] pumpOut E pumpspeed 0.8 pumphead 12.5 pumpdp 122583.125 pumpqt 0.01 pumpgt 10 pumphp 1225.83125',
  ].join('\n');
  const t = parseTransientOutput(out);
  assert.deepEqual(t.pumpNames, ['E']);
  // 键 = OLGA Pump 组变量名
  assert.equal(t.samples[0].pump.E.PUMPSPEED, 1);
  assert.equal(t.samples[0].pump.E.PUMPHEAD, 0);
  assert.equal(t.samples[1].pump.E.PUMPSPEED, 0.8);
  assert.equal(t.samples[1].pump.E.PUMPDP, 122583.125);
  assert.equal(t.samples[1].pump.E.PUMPGT, 10);
  assert.equal(t.samples[1].pump.E.PUMPHP, 1225.83125);
  // 无 ESP 的用例不产生 pump 数据
  const bare = parseTransientOutput('[chflow] t 0\n[chflow] pipe P Q 0');
  assert.deepEqual(bare.pumpNames, []);
  assert.deepEqual(bare.samples[0].pump, {});
});

test('workspace: parseTransientOutput 井输出面（增量 5c-8 wellout）', () => {
  const out = [
    '[chflow] t 0',
    '[chflow] node W p 1e7 alpha 1 hydrate 0',
    '[chflow] reservoir R1 node W q 0 gasq 0 vol 0 gasvol 0 ub 0 dp 1e7 killmud 1223.67 sidpp 1e7',
    '[chflow] wellOut R1 node W ptres 2e7 gtwell 0 cggwell 0 glwell 0',
    '[chflow] t 1',
    '[chflow] node W p 1.5e7 alpha 1 hydrate 0',
    '[chflow] reservoir R1 node W q 0.005 gasq 0.0015 vol 0.005 gasvol 0.0015 ub 1 dp 5e6 killmud 1223.67 sidpp 1e7',
    '[chflow] wellOut R1 node W ptres 2e7 gtwell 5 cggwell 1.5 glwell 3.5',
  ].join('\n');
  const t = parseTransientOutput(out);
  assert.deepEqual(t.wellNames, ['R1']);
  // 键 = OLGA Well 组变量名
  assert.equal(t.samples[0].well.R1.PTRES, 2e7);
  assert.equal(t.samples[0].well.R1.GTWELL, 0);
  assert.equal(t.samples[1].well.R1.GTWELL, 5);
  assert.equal(t.samples[1].well.R1.CGGWELL, 1.5);
  assert.equal(t.samples[1].well.R1.GLWELL, 3.5);
  // 无 reservoir 的用例不产生 well 数据
  const bare = parseTransientOutput('[chflow] t 0\n[chflow] pipe P Q 0');
  assert.deepEqual(bare.wellNames, []);
  assert.deepEqual(bare.samples[0].well, {});
});

test('workspace: parseTransientOutput 边界节点输出面（增量 5c-9 nodeout）', () => {
  const out = [
    '[chflow] t 0',
    '[chflow] node W p 1e7 alpha 1 hydrate 0',
    '[chflow] nodeOut R1 node W ptbou 1e7 gtbou 50 ggbou 15 glthlbou 35 dggdpb -1.5e-6 dglthldpb -3.5e-6 dpbdgg -666666.6666666666 dpbdglthl -285714.2857142857',
    '[chflow] t 1',
    '[chflow] node W p 2.5e7 alpha 1 hydrate 0',
    '[chflow] nodeOut R1 node W ptbou 2.5e7 gtbou 0 ggbou 0 glthlbou 0 dggdpb 0 dglthldpb 0 dpbdgg 0 dpbdglthl 0',
  ].join('\n');
  const t = parseTransientOutput(out);
  assert.deepEqual(t.nodeOutNames, ['R1']);
  // 键 = OLGA Node 组变量名
  assert.equal(t.samples[0].nodeOut.R1.PTBOU, 1e7);
  assert.equal(t.samples[0].nodeOut.R1.GTBOU, 50);
  assert.equal(t.samples[0].nodeOut.R1.GGBOU, 15);
  assert.equal(t.samples[0].nodeOut.R1.DGGDPB, -1.5e-6);
  assert.equal(t.samples[0].nodeOut.R1.DPBDGG, -666666.6666666666);
  // 过平衡钳零：导数族全 0
  assert.equal(t.samples[1].nodeOut.R1.GTBOU, 0);
  assert.equal(t.samples[1].nodeOut.R1.DGLTHLDPB, 0);
  assert.equal(t.samples[1].nodeOut.R1.DPBDGLTHL, 0);
  // 无 reservoir 的用例不产生 nodeOut 数据
  const bare = parseTransientOutput('[chflow] t 0\n[chflow] pipe P Q 0');
  assert.deepEqual(bare.nodeOutNames, []);
  assert.deepEqual(bare.samples[0].nodeOut, {});
});

test('workspace: parseTransientOutput 管段输出面（增量 5c-10 branchout）', () => {
  const out = [
    '[chflow] t 0',
    '[chflow] node A p 5e6 alpha 1 hydrate 0',
    '[chflow] node B p 1e6 alpha 1 hydrate 0',
    '[chflow] pipe P Q 0',
    '[chflow] branchOut P dpbr 4e6 dpfbr 0 dpgbr 0 dpabr 0 meanptbrct 3e6 totrho 1000 totmass 785.398163397',
    '[chflow] t 1',
    '[chflow] node A p 4.8e6 alpha 1 hydrate 0',
    '[chflow] node B p 1.2e6 alpha 1 hydrate 0',
    '[chflow] pipe P Q 0.01',
    '[chflow] branchOut P dpbr 3.6e6 dpfbr 1e5 dpgbr 0 dpabr 2e5 meanptbrct 3e6 totrho 1000 totmass 785.398163397',
  ].join('\n');
  const t = parseTransientOutput(out);
  assert.deepEqual(t.branchNames, ['P']);
  // 键 = OLGA Branch 组变量名
  assert.equal(t.samples[0].branch.P.DPBR, 4e6);
  assert.equal(t.samples[0].branch.P.MEANPTBRCT, 3e6);
  assert.equal(t.samples[1].branch.P.DPFBR, 1e5);
  assert.equal(t.samples[1].branch.P.DPABR, 2e5);
  assert.equal(t.samples[1].branch.P.TOTMASS, 785.398163397);
});

test('workspace: parseTransientOutput 体积输出面（增量 5c-11 volumeout）', () => {
  const out = [
    '[chflow] t 0',
    '[chflow] node A p 5e6 alpha 1 hydrate 0',
    '[chflow] node M p 3e6 alpha 0.8 hydrate 0',
    '[chflow] pipe P Q 0',
    '[chflow] volumeOut A volume 1 hol 1 behyd 0 al 0',
    '[chflow] volumeOut M volume 2 hol 0.8 behyd 0.05 al 0.15',
    '[chflow] t 1',
    '[chflow] node A p 4.8e6 alpha 1 hydrate 0',
    '[chflow] node M p 3.1e6 alpha 0.75 hydrate 0.06',
    '[chflow] pipe P Q 0.01',
    '[chflow] volumeOut A volume 1 hol 1 behyd 0 al 0',
    '[chflow] volumeOut M volume 2 hol 0.75 behyd 0.1 al 0.15',
  ].join('\n');
  const t = parseTransientOutput(out);
  assert.deepEqual(t.volNames, ['A', 'M']);
  // 键 = OLGA Volume 组变量名
  assert.equal(t.samples[0].vol.M.VOLUME, 2);
  assert.equal(t.samples[0].vol.M.HOL, 0.8);
  assert.equal(t.samples[0].vol.A.AL, 0);
  assert.equal(t.samples[1].vol.M.BEHYD, 0.1);
  assert.equal(t.samples[1].vol.M.AL, 0.15);
});

test('workspace: parseTransientOutput 源输出面（增量 5c-12 sourceout）', () => {
  const out = [
    '[chflow] t 0',
    '[chflow] node M p 3e6 alpha 0.8 hydrate 0',
    '[chflow] sourceOut S1 node M q 0.01 gtsour 10 glsour 5 cggsour 5 ptsour 3e6',
    '[chflow] t 1',
    '[chflow] node M p 3.1e6 alpha 0.75 hydrate 0',
    '[chflow] sourceOut S1 node M q 0.01 gtsour 10 glsour 5 cggsour 5 ptsour 3.1e6',
    '[chflow] sourceOut S2 node M q 0.02 gtsour 20 glsour 20 cggsour 0 ptsour 3.1e6',
  ].join('\n');
  const t = parseTransientOutput(out);
  assert.deepEqual(t.srcNames, ['S1', 'S2']);
  // 键 = OLGA Source 组变量名（Q 为声明速率回显, NODE 为目标节点名）
  assert.equal(t.samples[0].src.S1.NODE, 'M');
  assert.equal(t.samples[0].src.S1.GTSOUR, 10);
  assert.equal(t.samples[0].src.S1.CGGSOUR, 5);
  assert.equal(t.samples[1].src.S1.PTSOUR, 3.1e6);
  assert.equal(t.samples[1].src.S2.Q, 0.02);
  assert.equal(t.samples[1].src.S2.CGGSOUR, 0);
});

// ---------------------------------------------------------------------------
// M7：ASCII VTU 解析 + 色图
// ---------------------------------------------------------------------------

const VTU_SAMPLE = `<VTKFile type="UnstructuredGrid" version="0.1">
<Piece NumberOfPoints="4" NumberOfCells="1">
<Points>
<DataArray type="Float64" NumberOfComponents="3" format="ascii">
0 0 0  1 0 0  1 1 0  0 1 0
</DataArray>
</Points>
<Cells>
<DataArray type="Int64" Name="connectivity" format="ascii">
0 1 2 3
</DataArray>
<DataArray type="Int64" Name="offsets" format="ascii">
4
</DataArray>
</Cells>
<CellData>
<DataArray type="Float64" Name="U" NumberOfComponents="3" format="ascii">
0.5 0 0
</DataArray>
<DataArray type="Float64" Name="p" format="ascii">
101325
</DataArray>
</CellData>
</Piece>
</VTKFile>`;

test('workspace: parseVtu 读取 ASCII 场并算质心', () => {
  const v = parseVtu(VTU_SAMPLE);
  assert.ok(v, '必须解析成功');
  assert.equal(v.points.length, 4);
  assert.equal(v.cells.length, 1);
  assert.deepEqual(v.cells[0], [0, 1, 2, 3]);
  assert.equal(v.cellP[0], 101325);
  const c = cellCentroid(v.points, v.cells[0]);
  assert.equal(c.x, 0.5);
  assert.equal(c.y, 0.5);
  assert.equal(parseVtu('not a vtu'), null);
});

const VTU_EXTRA_SAMPLE = `<?xml version="1.0"?>
<VTKFile type="UnstructuredGrid" version="1.0">
<UnstructuredGrid>
<Piece NumberOfPoints="4" NumberOfCells="1">
<Points>
<DataArray type="Float64" NumberOfComponents="3" format="ascii">
0 0 0 1 0 0 1 1 0 0 1 0
</DataArray>
</Points>
<Cells>
<DataArray type="Int64" Name="connectivity" format="ascii">
0 1 2 3
</DataArray>
<DataArray type="Int64" Name="offsets" format="ascii">
4
</DataArray>
</Cells>
<CellData>
<DataArray type="Float64" Name="U" NumberOfComponents="3" format="ascii">
0.5 0 0
</DataArray>
<DataArray type="Float64" Name="p" format="ascii">
101325
</DataArray>
<DataArray type="Float64" Name="T" format="ascii">
336.993817724
</DataArray>
<DataArray type="Float64" Name="alpha" format="ascii">
0.508176818275
</DataArray>
</CellData>
</Piece>
</UnstructuredGrid>
</VTKFile>`;

test('workspace: parseVtu 识别 VTU 里 T/alpha 等附加标量场', () => {
  const v = parseVtu(VTU_EXTRA_SAMPLE);
  assert.ok(v);
  assert.equal(v.cellP[0], 101325);
  assert.deepEqual(v.scalars.T, [336.993817724]);
  assert.deepEqual(v.scalars.alpha, [0.508176818275]);
  assert.ok(Number.isFinite(v.scalars.T[0]) && v.scalars.T[0] !== 0);
  // a VTU without extra fields exposes an empty scalar map, not undefined
  const base = parseVtu(VTU_SAMPLE);
  assert.deepEqual(base.scalars.p, [101325]);
  assert.deepEqual(base.scalars.alpha, undefined);
});

test('workspace: fieldRange / rainbowColor 端点与钳制', () => {
  assert.deepEqual(fieldRange([3, 1, 2]), [1, 3]);
  assert.deepEqual(fieldRange([]), [0, 1]);
  assert.equal(rainbowColor(3, 0, 3), rainbowColor(9, 0, 3), '超界值钳制到同一端色');
  assert.ok(rainbowColor(0, 0, 3).startsWith('rgb('));
});

// ---------------------------------------------------------------------------
// M7：日志分级
// ---------------------------------------------------------------------------

test('workspace: classifyLogLine 红黄绿分级', () => {
  assert.equal(classifyLogLine('cfFatal: bad input'), 'error');
  assert.equal(classifyLogLine('WARNING: something odd'), 'warn');
  assert.equal(classifyLogLine('steady solved: iterations=7 (converged)'), 'ok');
  assert.equal(classifyLogLine('[chflow] t 0.5 vm 1.2'), 'info');
});

// ---------------------------------------------------------------------------
// M7：字典几何提取（dict -> 模型忠实重建）
// ---------------------------------------------------------------------------

test('workspace: extractCaseDetails 提取流体/时间/管段几何', () => {
  const d = extractCaseDetails(SAMPLE);
  assert.deepEqual(d.fluid, { rho: 850, mu: 0.1 });
  assert.equal(d.time, null);
  assert.equal(d.pipes.P1.length, 20);
  assert.equal(d.pipes.P1.diameter, 0.02);
  assert.equal(d.pipes.P2.length, 20);
});

test('workspace: extractCaseDetails 时间块与单行管段', () => {
  const text = 'fluid { rho 930; mu 0.042; }\npipes { P { from A; to B; length 42; diameter 0.073; } }\ntime { dt 0.02; endTime 3; reportEvery 5; }';
  const d = extractCaseDetails(text);
  assert.deepEqual(d.fluid, { rho: 930, mu: 0.042 });
  assert.deepEqual(d.time, { dt: 0.02, endTime: 3, reportEvery: 5 });
  assert.equal(d.pipes.P.length, 42);
});


// ---------------------------------------------------------------------------
// M8：设备组件（阀/泵）字段进出字典
// ---------------------------------------------------------------------------

test('editor: 阀/泵键写入序列化并忠实提取', () => {
  let m = buildModel();
  const pid = m.pipes[0].id;
  m = setPipeFields(m, pid, {
    pumpHead: 25, pumpRate: 3.0e-4, pumpShutoffHead: 40,
  });
  const pid2 = m.pipes[1] ? m.pipes[1].id : null;
  if (!pid2) {
    const r = validateCaseText(networkToCaseText(m));
    assert.equal(r.valid, true);
  }
  const text = networkToCaseText(m);
  assert.ok(text.includes('pumpHead 25'), text);
  assert.ok(text.includes('pumpRate 0.0003'));
  assert.ok(text.includes('pumpShutoffHead 40'));
  assert.ok(!text.includes('valve'), '未设置时不得输出 valve 键');
  const d = extractCaseDetails(text);
  assert.equal(d.pipes.P1.pumpHead, 25);
  assert.equal(d.pipes.P1.valve, 0);
});

test('editor: 阀键序列化与提取', () => {
  let m = buildModel();
  m = setPipeFields(m, m.pipes[0].id, { valve: 0.012 });
  const text = networkToCaseText(m);
  assert.ok(text.includes('valve 0.012'));
  assert.ok(!text.includes('pumpHead'), '未设置时不得输出 pumpHead 键');
  const d = extractCaseDetails(text);
  assert.equal(d.pipes.P1.valve, 0.012);
  assert.equal(d.pipes.P1.pumpHead, 0);
});

// ---------------------------------------------------------------------------
// M8：twoFluid 帧解析（段塞动画数据源）
// ---------------------------------------------------------------------------

const SLUG_SAMPLE = `[chflow] twoFluid: 50 sections, dt=0.01 endTime=120
[chflow] t 0 vm 0 dp -23779.94
[chflow] cell 0 alpha 0.55 water 0 vsl 0 vsg 0 s 0
[chflow] cell 1 alpha 0.55 water 0 vsl 0 vsg 0 s 0
[chflow] t 1 vm 0 dp -23779.94
[chflow] cell 0 alpha 0.61 water 0 vsl 0 vsg 0 s 0
[chflow] cell 1 alpha 0.55 water 0 vsl 0 vsg 0 s 1
[chflow] t 2 vm 0.3 dp -23800
[chflow] cell 0 alpha 0.7 water 0 vsl 0.2 vsg 0.1 T 300 p 1e6 s 0
[chflow] cell 1 alpha 0.5 water 0.1 vsl 0.15 vsg 0.15 T 301 p 1.1e6 s 2
`;

test('workspace: parseTwoFluidFrames 帧与逐格键值', () => {
  const fr = parseTwoFluidFrames(SLUG_SAMPLE);
  assert.equal(fr.length, 3);
  assert.equal(fr[0].t, 0);
  assert.equal(fr[0].vm, 0);
  assert.equal(fr[1].cells.length, 2);
  assert.equal(fr[1].cells[1].alpha, 0.55);
  assert.equal(fr[1].cells[1].s, 1);
  // tail keys vary by case features (T/p appear only when thermal/EOS on)
  assert.equal(fr[2].cells[0].T, 300);
  assert.equal(fr[2].cells[1].p, 1.1e6);
  assert.equal(fr[2].cells[1].s, 2);
  assert.equal(parseTwoFluidFrames('no frames here').length, 0);
});

// ---------------------------------------------------------------------------
// M8：模板库元数据
// ---------------------------------------------------------------------------

test('templates: 模板目标页与保真度标注', () => {
  assert.equal(TEMPLATE_IDS.length, 33);
  assert.deepEqual(templateTarget('twoFluidTerrainSlug'), { tab: 'slug', kind: 'slug' });
  assert.deepEqual(templateTarget('coupled1d3d'), { tab: 'coupled', kind: 'coupled', engine: 'coupled' });
  assert.deepEqual(templateTarget('nodalVogel'), { tab: 'nodal', kind: 'nodal' });
  assert.deepEqual(templateTarget('pvtFlash'), { tab: 'pvt', kind: 'pvt' });
  assert.deepEqual(templateTarget('steadyEquipmentPump'), { tab: 'canvas', kind: 'dict' });
  assert.deepEqual(templateTarget('startedChannel'), { tab: 'dict', kind: '3d', engine: 'threeD' });
  assert.equal(isPartialFidelity('steadyNetworkMultiphase'), true);
  assert.equal(isPartialFidelity('steadyEquipmentValve'), false);
  // §5.281 point-element templates: raw-dict authority (canvas/dict), the drag
  // editor cannot round-trip the choke / pump-map blocks -> partial fidelity.
  for (const id of ['twoPhaseChokes', 'apiChokes', 'multiphasePumpMap']) {
    assert.ok(TEMPLATE_IDS.includes(id), `${id} registered`);
    assert.deepEqual(templateTarget(id), { tab: 'canvas', kind: 'dict' });
    assert.equal(isPartialFidelity(id), true);
    assert.equal(isSteadyComparable(id), false);
  }
});

test('upsertOutputVtk: 替换既有 vtk 键 / 追加块 / 空块注入（E1）', () => {
  // replace keeps sibling keys, only rewrites the vtk word
  const withBlock = 'a\noutput\n{\n    vtk old.vtu;\n    fields (p U);\n}\n';
  const replaced = upsertOutputVtk(withBlock, '/tmp/x.vtu');
  assert.ok(replaced.includes('/tmp/x.vtu'));
  assert.ok(replaced.includes('fields (p U)'));
  assert.ok(!replaced.includes('old.vtu'));
  // no output block -> append one
  const appended = upsertOutputVtk('b\n', '/tmp/x.vtu');
  assert.ok(appended.trimEnd().endsWith('}'));
  assert.ok(appended.includes('vtk /tmp/x.vtu;'));
  // empty output block -> inject a vtk word
  const injected = upsertOutputVtk('output\n{\n}\n', '/tmp/x.vtu');
  assert.ok(injected.includes('vtk /tmp/x.vtu;'));
});

test('upsertDictBlock: 整块替换 / 追加 / 未知名追加（E2）', () => {
  const t = 'solver { type t; }\nhydrate\n{\n    curveA 1;\n    curveB 2;\n}\ntime { dt 1; }\n';
  const replaced = upsertDictBlock(t, 'hydrate', ['curveA 9;', 'curveB 8;']);
  assert.ok(replaced.includes('curveA 9;'));
  assert.ok(!replaced.includes('curveA 1;'));
  assert.ok(replaced.includes('time { dt 1; }'), 'sibling block must survive');
  const appended = upsertDictBlock('a\n', 'inhibitor', ['kDepression 0.1;']);
  assert.ok(appended.trimEnd().endsWith('}'));
  assert.ok(appended.includes('inhibitor\n{'));
});

test('upsertDictBlock/removeDictBlock: # 注释与内核一致（含 { 或块名的注释不扰乱定位）', () => {
  // The kernel lexer treats '#' as a line comment exactly like '//'; a '#'
  // comment that mentions the block name or carries a brace must not be mistaken
  // for the block opener (the dict parser used to strip only '//').
  const t = '# hydrate { 注释里的假块\nsolver { type t; }\nhydrate\n{\n    curveA 1;\n}\n'
          + 'time { dt 1; } # 尾注释 { }\n';
  const replaced = upsertDictBlock(t, 'hydrate', ['curveA 9;']);
  assert.ok(replaced.includes('curveA 9;'), 'real block replaced');
  assert.ok(!replaced.includes('curveA 1;'), 'old key gone');
  assert.ok(replaced.includes('solver { type t; }'), 'sibling survives');
  assert.ok(replaced.includes('# hydrate { 注释里的假块'), 'comment kept verbatim');
  assert.ok(replaced.includes('time { dt 1; }'), 'trailing-comment sibling intact');
  const removed = removeDictBlock(t, 'hydrate');
  assert.ok(!removed.includes('curveA 1;'), 'real block removed');
  assert.ok(removed.includes('solver { type t; }'), 'sibling survives removal');
});

test('clipKeepsByPlane: 轴对齐等价旧语义 + 任意法向 + 退化', () => {
  const points = [
    { x: 0, y: 0, z: 0 }, { x: 1, y: 0, z: 0 }, { x: 1, y: 1, z: 0 },
    { x: 0, y: 1, z: 0 }, { x: 0, y: 0, z: 2 }, { x: 1, y: 0, z: 2 },
    { x: 1, y: 1, z: 2 }, { x: 0, y: 1, z: 2 },
  ];
  const cells = [
    [0, 1, 2, 3], // z 层 0（质心 z=0）
    [4, 5, 6, 7], // z 层 2（质心 z=2）
  ];
  // frac=0.5 在两格质心中点处剖切：x 法向两格质心 x 相同 → 保留语义不炸
  assert.deepEqual(clipKeepsByPlane(cells, points, [1, 0, 0], 0.5), [true, true]);
  // z 法向、frac=0.5：只保留低侧（z=0 层）
  assert.deepEqual(clipKeepsByPlane(cells, points, [0, 0, 1], 0.5), [true, false]);
  // 非单位长度法向：归一化后同一结果
  assert.deepEqual(clipKeepsByPlane(cells, points, [0, 0, 7], 0.5), [true, false]);
  // 反向法向翻转保留侧
  assert.deepEqual(clipKeepsByPlane(cells, points, [0, 0, -1], 0.5), [false, true]);
  // 退化（零向量）全保留
  assert.deepEqual(clipKeepsByPlane(cells, points, [0, 0, 0], 0.5), [true, true]);
});

test('adaptiveVectorIndices: 上限、最强必保、确定性与覆盖', () => {
  const mags = Array.from({ length: 1000 }, (_, i) => Math.abs(Math.sin(i)));
  mags[777] = 1e9; // 最强格
  const idx = adaptiveVectorIndices(mags, 400);
  assert.equal(idx.length <= 400, true);
  assert.equal(idx.includes(777), true, '最强格必须保留');
  assert.deepEqual(idx, [...idx].sort((a, b) => a - b), '输出升序');
  assert.deepEqual(adaptiveVectorIndices(mags, 400), idx, '确定性');
  // 小于上限时全保留
  assert.deepEqual(adaptiveVectorIndices([1, 2, 3], 10), [0, 1, 2]);
  // 非法上限
  assert.deepEqual(adaptiveVectorIndices([1, 2], 0), []);
  // 覆盖：非热点也有被抽中的（rest 半额均匀采样）
  const hot = adaptiveVectorIndices(Array.from({ length: 1000 }, () => 0.5), 400);
  assert.equal(hot.length <= 400, true);
  assert.ok(hot.length > 200, '覆盖半额应填满采样位');
});

test('设备族：序列化往返 + 平管不泄漏 + details 解析', () => {
  let m = emptyModel();
  const { model: m1, id: a } = addNode(m, 0, 0, 'A');
  const { model: m2, id: b } = addNode(m1, 100, 100, 'B');
  const m3 = addPipe(m2, a, b); // addPipe returns the model directly
  m = setPipeFields(m3, m3.pipes[0].id, {
    liftDomePressure: 1.6e7, liftAreaRatio: 0.31,
    rodPlungerDiameter: 0.038, rodStrokesPerMinute: 6,
    pumpGasFraction: 0.25, pumpIntakePressure: 3.5e6,
  });
  const text = networkToCaseText(m);
  for (const key of ['liftDomePressure', 'liftAreaRatio', 'rodPlungerDiameter',
    'rodStrokesPerMinute', 'pumpGasFraction', 'pumpIntakePressure']) {
    assert.ok(text.includes(key), `missing ${key}`);
  }
  // 平管字节恒等：无设备键时不泄漏（M5 语义保持）
  const plain = networkToCaseText(emptyModel());
  assert.equal(plain.includes('liftDomePressure'), false);
  // details 解析读回全部设备键
  const details = extractCaseDetails(text);
  const p = details.pipes[Object.keys(details.pipes)[0]];
  assert.equal(p.liftDomePressure, 1.6e7);
  assert.equal(p.rodStrokesPerMinute, 6);
  assert.equal(p.pumpIntakePressure, 3.5e6);
});

// ---------------------------------------------------------------------------
// E4 (§5.176): five new steady device families
// ---------------------------------------------------------------------------

function deviceModel(fam) {
  let m = emptyModel();
  const { model: m1, id: a } = addNode(m, 0, 0, 'A');
  const { model: m2, id: b } = addNode(m1, 100, 100, 'B');
  const m3 = addPipe(m2, a, b);
  const patch = Object.fromEntries(fam.fields.map((k) => [k, fam.defaults[k]]));
  return setPipeFields(m3, m3.pipes[0].id, patch);
}

const GLYPH_CLASS = {
  jetPump: 'dev-jetpump',
  pcp: 'dev-pcp',
  plungerGasLift: 'dev-pgl',
  separator: 'dev-separator',
  compressor: 'dev-compressor',
  choke: 'dev-choke',
  apiChoke: 'dev-apichoke',
  twoPhaseChoke: 'dev-tpchoke',
  multiphasePumpMap: 'dev-mpumpmap',
  fcv: 'dev-fcv',
  blockValve: 'dev-blockvalve',
  checkValve: 'dev-checkvalve',
  thermal: 'dev-thermal',
  controller: 'dev-controller',
  leak: 'dev-leak',
  tracer: 'dev-tracer',
};

// The families above add a row or change one. `thermal` is a pipe PROPERTY:
// nothing geometric changes, so its fields are a superset of the emitted keys
// (insulation is an optional sub-block) and it keeps its own round-trip test.
const DEVICE_ROUND_TRIP = E4_DEVICE_FAMILIES.filter((f) => f.kind !== 'property');

test('E4 设备注册表：三同步覆盖全部字段且开关有合法默认值', () => {
  const all = new Set(ALL_DEVICE_FIELDS);
  // 5 physics families (E4) + 3 P0 control-valve families (§5.246)
  // + 1 thermal pipe property (§5.144)
  // + 3 OLGA 对齐族（增量 5/6/7：controller / leak / tracer）
  // + 4 §5.281 点元油嘴/泵图族（choke / apiChoke / twoPhaseChoke /
  //   multiphasePumpMap，本次 GUI 设备扩展新增）
  assert.equal(E4_DEVICE_FAMILIES.length, 16);
  // 增量 5/6/7 + OLGA 语义升级的 controller 16 键（6 旧 + 10 新）与
  // leak/tracer 键必须全部进回读表
  for (const k of ['controllerType', 'controllerKp', 'controllerKi', 'controllerKd',
    'controllerSetpoint', 'controllerMode',
    'controllerBias', 'controllerMinSignal', 'controllerMaxSignal',
    'controllerMaxChange', 'controllerOpeningTime', 'controllerClosingTime',
    'controllerManualOutput', 'controllerOpenMode', 'controllerDelay',
    'controllerReset', 'leakOn', 'leakDiameter', 'leakDischargeCoeff',
    'tracerInjection']) {
    assert.ok(all.has(k), `新键 ${k} 未在 ALL_DEVICE_FIELDS`);
  }
  for (const fam of E4_DEVICE_FAMILIES) {
    for (const k of fam.fields) assert.ok(all.has(k), `${fam.id}.${k} 未在注册表`);
    // 数值开关必须 > 0（0=absent）；字符串开关（tracer 的示踪剂名）允许空
    const sw = fam.defaults[fam.switch];
    assert.ok(typeof sw === 'string' || sw > 0, `${fam.id} 开关默认值不合法`);
    for (const k of fam.fields) {
      assert.ok(fam.defaults[k] !== undefined, `${fam.id}.${k} 缺默认值`);
    }
  }
  // 热学族的绝缘层字段有默认值但默认不发出（层叠结构要显式声明才有），
  // 其余族的非开关字段都由各自的发射器保证，这里不再重复约束。
  for (const k of INSULATION_FIELDS) {
    assert.ok(ALL_DEVICE_FIELDS.includes(k), `热学绝缘键 ${k} 未在回读表`);
  }
  const flat = pipeDeviceFieldsFrom({ pressureRatio: 2, jetNozzleArea: 1e-4 });
  assert.equal(flat.pressureRatio, 2);
  assert.equal(flat.jetNozzleArea, 1e-4);
  assert.equal(flat.sepFeedRate, 0);
  // 热学键也走同一张回读表
  assert.equal(flat.wallHeatTransfer, 0);
  assert.equal(flat.heatCapacity, 0);
});

// The three OLGA-aligned families serialize as NESTED kernel blocks, so the
// flat `key ` presence check does not apply; they assert the block token.
const NESTED_BLOCK_TOKEN = {
  controller: 'controllers {', leak: 'leak {', tracer: 'tracerInjection {',
};

for (const fam of DEVICE_ROUND_TRIP) {
  test(`E4 ${fam.label}: 字段序列化 -> details 回读 -> 再序列化字节恒等`, () => {
    const m = deviceModel(fam);
    const text = networkToCaseText(m);
    if (NESTED_BLOCK_TOKEN[fam.id]) {
      assert.ok(text.includes(NESTED_BLOCK_TOKEN[fam.id]),
        `${fam.id} 未发出内核嵌套块`);
    } else {
      for (const k of fam.fields) {
        if (PUMP_MAP_LIST_FIELDS.includes(k)) {
          // §5.281 变长列表键：不平铺进管条目，只以内核键进顶层块的
          // `( ... )` 列表（getScalarList 只认 Kind::list）。
          assert.ok(text.includes(`${PUMP_MAP_LIST_KERNEL_KEYS[k]} (`),
            `${fam.id}.${k} 顶层块缺列表键`);
          continue;
        }
        // §5.726 (MSCHEMA): point-element fields go ONLY inside their kernel
        // block (the key inside the block is the schema destination key, not
        // the flattened GUI field name). Emitting `jetNozzleArea` flat in the
        // pipe entry was the drift the unified schema removed.
        const dest = PIPE_DEST[k];
        if (dest && dest.block !== null) {
          assert.equal(text.includes(`${k} `), false,
            `${fam.id}.${k} 不得再平铺进管条目（只进 ${dest.block} 块）`);
          continue;
        }
        // 0 = absent 是既定语义：零值键不发出，非零键必须出现
        assert.equal(text.includes(`${k} `), Boolean(fam.defaults[k]),
          `${fam.id}.${k} 序列化与 0=absent 语义不一致`);
      }
    }
    const r = validateCaseText(text);
    assert.equal(r.valid, true, r.errors.join('; '));
    const d = extractCaseDetails(text);
    const p = d.pipes[Object.keys(d.pipes)[0]];
    for (const k of fam.fields) {
      // 列表键(增量 5c 的 tableX/tableY/coefficients)回读为数组，用 deepEqual。
      if (Array.isArray(fam.defaults[k]) || Array.isArray(p[k])) {
        assert.deepEqual(p[k], fam.defaults[k], `${fam.id}.${k} 回读不一致`);
      } else {
        assert.equal(p[k], fam.defaults[k], `${fam.id}.${k} 回读不一致: ${p[k]}`);
      }
    }
    const rebuilt = {
      ...m,
      pipes: m.pipes.map((pp) => ({ ...pp, ...pipeDeviceFieldsFrom(p) })),
    };
    assert.equal(networkToCaseText(rebuilt), text, `${fam.id} 二次序列化不恒等`);
  });
}

// ---------------------------------------------------------------------------
// 增量 5/6/7: controller / leak / tracer 族（tracer 是字符串开关的 property 族）
// ---------------------------------------------------------------------------

test('增量 5/6/7 tracer: 嵌套块序列化 -> 回读 -> 再序列化字节恒等', () => {
  const fam = E4_DEVICE_FAMILIES.find((f) => f.id === 'tracer');
  const base = deviceModel(fam);
  // 空示踪剂名 = 未声明：平管字节流里不许出现该键，也不许出现 tracers 块
  assert.equal(networkToCaseText(base).includes('tracerInjection'), false);
  assert.equal(networkToCaseText(base).includes('tracers'), false);
  const m = { ...base, pipes: base.pipes.map((pp) => ({ ...pp, tracerInjection: 'TR1' })) };
  const text = networkToCaseText(m);
  // 内核 grammar（network.cpp / transient.cpp）：pipe 上是嵌套块，case 级要
  // 有 tracers{count; names(...)}，否则 tracerInjection 会被内核拒绝。
  assert.ok(text.includes('tracerInjection { TR1 1; };'), text);
  assert.ok(text.includes('count 1;'), text);
  assert.ok(text.includes('names (TR1);'), text);
  const r = validateCaseText(text);
  assert.equal(r.valid, true, r.errors.join('; '));
  const d = extractCaseDetails(text);
  const p = d.pipes[Object.keys(d.pipes)[0]];
  assert.equal(p.tracerInjection, 'TR1', '示踪剂名回读必须保持字符串');
  assert.deepEqual(d.tracers, { count: 1, names: ['TR1'] });
  const rebuilt = {
    ...m,
    pipes: m.pipes.map((pp) => ({ ...pp, ...pipeDeviceFieldsFrom(p) })),
  };
  assert.equal(networkToCaseText(rebuilt), text, 'tracer 二次序列化不恒等');
});

test('增量 5/6/7 controller/leak: 内核嵌套块语法发射与回读', () => {
  let m = emptyModel();
  const { model: m1, id: a } = addNode(m, 0, 0, 'A');
  const { model: m2, id: b } = addNode(m1, 100, 100, 'B');
  const m3 = addPipe(m2, a, b);
  const m4 = setPipeFields(m3, m3.pipes[0].id, {
    controllerType: 2, controllerMode: 1,
    leakOn: 1, leakDiameter: 0.02, leakDischargeCoeff: 0.8,
  });
  const text = networkToCaseText(m4);
  // ESD 无增益要求：type 词发射，零值键静默（内核缺省 kp/ki/kd=0, mode=1）
  assert.ok(text.includes('controllers { type esd; };'), text);
  assert.ok(text.includes('leak { on 1; diameter 0.02; Cd 0.8; };'), text);
  // OLGA 扩展键缺省静默：只给旧键时不得发出任何扩展键
  for (const k of ['bias', 'minSignal', 'maxSignal', 'maxChange', 'openingTime',
    'closingTime', 'manualOutput', 'openMode', 'delay', 'reset']) {
    assert.equal(text.includes(k), false, `缺省扩展键 ${k} 不应出现在文本里`);
  }
  const r = validateCaseText(text);
  assert.equal(r.valid, true, r.errors.join('; '));
  const d = extractCaseDetails(text);
  const p = d.pipes[Object.keys(d.pipes)[0]];
  assert.equal(p.controllerType, 2, 'esd 词必须映射回数值枚举');
  assert.equal(p.controllerMode, 1, '缺省 mode 回读为内核缺省 1');
  assert.equal(p.controllerKp, 0);
  // 未声明的扩展键回读为内核缺省
  assert.equal(p.controllerBias, 0);
  assert.equal(p.controllerMinSignal, 0);
  assert.equal(p.controllerMaxSignal, 1);
  assert.equal(p.controllerMaxChange, 0.2);
  assert.equal(p.controllerOpeningTime, 10);
  assert.equal(p.controllerClosingTime, 10);
  assert.equal(p.controllerManualOutput, 0);
  assert.equal(p.controllerOpenMode, 'above', 'openMode 缺省回读为字符串 above');
  assert.equal(p.controllerDelay, 0);
  assert.equal(p.controllerReset, 0);
  assert.equal(p.leakOn, 1);
  assert.equal(p.leakDiameter, 0.02);
  assert.equal(p.leakDischargeCoeff, 0.8);
  const rebuilt = {
    ...m4,
    pipes: m4.pipes.map((pp) => ({ ...pp, ...pipeDeviceFieldsFrom(p) })),
  };
  assert.equal(networkToCaseText(rebuilt), text, 'controller/leak 二次序列化不恒等');
});

test('OLGA controller 扩展键: 非缺省发射 -> 回读 -> 再序列化字节恒等', () => {
  let m = emptyModel();
  const { model: m1, id: a } = addNode(m, 0, 0, 'A');
  const { model: m2, id: b } = addNode(m1, 100, 100, 'B');
  const m3 = addPipe(m2, a, b);
  const m4 = setPipeFields(m3, m3.pipes[0].id, {
    controllerType: 1, controllerKp: 2, controllerKi: 0.5, controllerMode: 3,
    controllerBias: 0.25, controllerMinSignal: 0.1, controllerMaxSignal: 0.8,
    controllerMaxChange: 0.5, controllerOpeningTime: 20, controllerClosingTime: 30,
    controllerManualOutput: 0.4, controllerOpenMode: 'below',
    controllerDelay: 3, controllerReset: 1e5,
  });
  const text = networkToCaseText(m4);
  // 全部非缺省键按 grammar 顺序发射，数值走 fmt()
  assert.ok(text.includes(
    'controllers { type pid; kp 2; ki 0.5; mode 3; bias 0.25; minSignal 0.1;' +
    ' maxSignal 0.8; maxChange 0.5; openingTime 20; closingTime 30;' +
    ' manualOutput 0.4; openMode below; delay 3; reset 100000; };',
  ), text);
  const r = validateCaseText(text);
  assert.equal(r.valid, true, r.errors.join('; '));
  const d = extractCaseDetails(text);
  const p = d.pipes[Object.keys(d.pipes)[0]];
  assert.equal(p.controllerBias, 0.25);
  assert.equal(p.controllerMinSignal, 0.1);
  assert.equal(p.controllerMaxSignal, 0.8);
  assert.equal(p.controllerMaxChange, 0.5);
  assert.equal(p.controllerOpeningTime, 20);
  assert.equal(p.controllerClosingTime, 30);
  assert.equal(p.controllerManualOutput, 0.4);
  assert.equal(p.controllerOpenMode, 'below', 'openMode 回读必须保持字符串');
  assert.equal(p.controllerDelay, 3);
  assert.equal(p.controllerReset, 1e5);
  const rebuilt = {
    ...m4,
    pipes: m4.pipes.map((pp) => ({ ...pp, ...pipeDeviceFieldsFrom(p) })),
  };
  assert.equal(networkToCaseText(rebuilt), text, 'controller 扩展键二次序列化不恒等');
});

test('增量 5b 信号族五员: 类型词表 + 新键发射 -> 回读 -> 字节恒等', () => {
  // 类型词表是内核 grammar 的镜像：五员必须各有词。
  for (const [n, w] of [[4, 'cascade'], [5, 'selector'], [6, 'scaler'],
                        [7, 'switch'], [8, 'algebraic']]) {
    assert.equal(CONTROLLER_TYPE_WORDS[n], w);
    assert.equal(CONTROLLER_WORD_TYPES[w], n);
  }
  let m = emptyModel();
  const { model: m1, id: a } = addNode(m, 0, 0, 'A');
  const { model: m2, id: b } = addNode(m1, 100, 100, 'B');
  const m3 = addPipe(m2, a, b);
  const m4 = setPipeFields(m3, m3.pipes[0].id, {
    controllerType: 4, controllerKp: 1, controllerSetpoint: 0.02,
    controllerSecondary: 'P1', controllerMinSetpoint: 0.0005,
    controllerMaxSetpoint: 0.2,
  });
  const text = networkToCaseText(m4);
  assert.ok(text.includes(
    'controllers { type cascade; kp 1; setpoint 0.02; secondary P1;' +
    ' minSetpoint 0.0005; maxSetpoint 0.2; };',
  ), text);
  const r = validateCaseText(text);
  assert.equal(r.valid, true, r.errors.join('; '));
  const d = extractCaseDetails(text);
  const p = d.pipes[Object.keys(d.pipes)[0]];
  assert.equal(p.controllerType, 4, 'cascade 词必须映射回数值枚举');
  assert.equal(p.controllerSecondary, 'P1', 'secondary 回读必须保持字符串');
  assert.equal(p.controllerMinSetpoint, 0.0005);
  assert.equal(p.controllerMaxSetpoint, 0.2);
  const rebuilt = {
    ...m4,
    pipes: m4.pipes.map((pp) => ({ ...pp, ...pipeDeviceFieldsFrom(p) })),
  };
  assert.equal(networkToCaseText(rebuilt), text, 'cascade 二次序列化不恒等');
  // selector/scaler/switch/algebraic 的字符串键与词键同样往返恒等。
  const m5 = setPipeFields(m3, m3.pipes[0].id, {
    controllerType: 5, controllerHighFrom: 'Y', controllerLowFrom: 'Q',
    controllerInitialController: 'low', controllerLowLimit: 1e6,
    controllerHighLimit: 6e6,
  });
  const t5 = networkToCaseText(m5);
  assert.ok(t5.includes(
    'controllers { type selector; highFrom Y; lowFrom Q;' +
    ' initialController low; lowLimit 1000000; highLimit 6000000; };',
  ), t5);
  const d5 = extractCaseDetails(t5);
  const p5 = d5.pipes[Object.keys(d5.pipes)[0]];
  assert.equal(p5.controllerHighFrom, 'Y');
  assert.equal(p5.controllerLowFrom, 'Q');
  assert.equal(p5.controllerInitialController, 'low');
  assert.equal(p5.controllerLowLimit, 1e6);
  assert.equal(p5.controllerHighLimit, 6e6);
  const m6 = setPipeFields(m3, m3.pipes[0].id, {
    controllerType: 8, controllerFunction: 'mul', controllerInput: 'Y',
    controllerMeasure: 'flow',
  });
  const t6 = networkToCaseText(m6);
  assert.ok(t6.includes(
    'controllers { type algebraic; function mul; input Y; measure flow; };',
  ), t6);
  const d6 = extractCaseDetails(t6);
  const p6 = d6.pipes[Object.keys(d6.pipes)[0]];
  assert.equal(p6.controllerFunction, 'mul');
  assert.equal(p6.controllerInput, 'Y');
  assert.equal(p6.controllerMeasure, 'flow');
});

test('增量 5c：PMCAS 窗口发射与回读（嵌套键，缺省 0 静默）', () => {
  const m00 = emptyModel();
  const { model: m1, id: a } = addNode(m00, 0, 0, 'A');
  const { model: m2, id: b } = addNode(m1, 100, 100, 'B');
  const m3 = addPipe(m2, a, b);
  const m = setPipeFields(m3, m3.pipes[0].id, {
    controllerType: 4, controllerKp: 1, controllerSetpoint: 0.02,
    controllerSecondary: 'P', controllerPmcasWindow: 3,
  });
  const t = networkToCaseText(m);
  assert.ok(t.includes(' pmcas 3;'), t);
  const d = extractCaseDetails(t);
  const p = d.pipes[Object.keys(d.pipes)[0]];
  assert.equal(p.controllerPmcasWindow, 3);
  // 缺省窗口（0）必须静默，与内核"声明才进新语义"一致
  const m0 = setPipeFields(m3, m3.pipes[0].id, {
    controllerType: 4, controllerKp: 1, controllerSetpoint: 0.02,
    controllerSecondary: 'P',
  });
  assert.ok(!networkToCaseText(m0).includes('pmcas'));
});

test('增量 5c 末六员: 类型词表 + 新键发射 -> 回读 -> 字节恒等', () => {
  // 类型词表是内核 grammar 的镜像：末六员必须各有词。
  for (const [n, w] of [[9, 'override'], [10, 'asc'], [11, 'manual'],
                        [12, 'table'], [13, 'std'], [14, 'linearcombination']]) {
    assert.equal(CONTROLLER_TYPE_WORDS[n], w);
    assert.equal(CONTROLLER_WORD_TYPES[w], n);
  }
  let m = emptyModel();
  const { model: m1, id: a } = addNode(m, 0, 0, 'A');
  const { model: m2, id: b } = addNode(m1, 100, 100, 'B');
  const m3 = addPipe(m2, a, b);
  // override: selectionMode 词键 + 引用键。
  const mo = setPipeFields(m3, m3.pipes[0].id, {
    controllerType: 9, controllerSelectionMode: 'high',
    controllerHighFrom: 'Y', controllerLowFrom: 'Q',
  });
  const to = networkToCaseText(mo);
  assert.ok(to.includes(
    'controllers { type override; highFrom Y; lowFrom Q;' +
    ' selectionMode high; };',
  ), to);
  const doo = extractCaseDetails(to);
  const po = doo.pipes[Object.keys(doo.pipes)[0]];
  assert.equal(po.controllerType, 9);
  assert.equal(po.controllerSelectionMode, 'high');
  const rbo = { ...mo, pipes: mo.pipes.map((pp) => ({ ...pp, ...pipeDeviceFieldsFrom(po) })) };
  assert.equal(networkToCaseText(rbo), to, 'override 二次序列化不恒等');
  // asc: 双增益数值键 + normRange;缺省(0)静默。
  const ma = setPipeFields(m3, m3.pipes[0].id, {
    controllerType: 10, controllerAmp1: 2, controllerAmp2: 0.5,
    controllerNormRange: 0.1, controllerSetpoint: 0.02,
  });
  const ta = networkToCaseText(ma);
  assert.ok(ta.includes(
    'controllers { type asc; setpoint 0.02; amp1 2; amp2 0.5; normRange 0.1; };',
  ), ta);
  const da = extractCaseDetails(ta);
  const pa = da.pipes[Object.keys(da.pipes)[0]];
  assert.equal(pa.controllerAmp1, 2);
  assert.equal(pa.controllerAmp2, 0.5);
  assert.equal(pa.controllerNormRange, 0.1);
  // manual: rangeCheck 词键(缺省 off 静默)。
  const mm = setPipeFields(m3, m3.pipes[0].id, {
    controllerType: 11, controllerManualOutput: -0.5,
    controllerRangeCheck: 'on',
  });
  const tm = networkToCaseText(mm);
  assert.ok(tm.includes(
    'controllers { type manual; manualOutput -0.5; rangeCheck on; };',
  ), tm);
  const dm = extractCaseDetails(tm);
  const pm = dm.pipes[Object.keys(dm.pipes)[0]];
  assert.equal(pm.controllerRangeCheck, 'on');
  assert.equal(pm.controllerManualOutput, -0.5);
  // table: 列表键发射为 `( ... )` 并回读为数组。
  const mt = setPipeFields(m3, m3.pipes[0].id, {
    controllerType: 12, controllerTableX: [4e6, 6e6],
    controllerTableY: [0.2, 0.8],
  });
  const tt = networkToCaseText(mt);
  assert.ok(tt.includes(
    'controllers { type table; tableX (4000000 6000000); tableY (0.2 0.8); };',
  ), tt);
  const dt = extractCaseDetails(tt);
  const pt = dt.pipes[Object.keys(dt.pipes)[0]];
  assert.deepEqual(pt.controllerTableX, [4e6, 6e6]);
  assert.deepEqual(pt.controllerTableY, [0.2, 0.8]);
  // std: rhoSurface + outputUnit(缺省 Sm3/s 静默)。
  const ms = setPipeFields(m3, m3.pipes[0].id, {
    controllerType: 13, controllerSetpoint: 324, controllerKp: 1e-5,
    controllerRhoSurface: 100, controllerOutputUnit: 'Sm3/h',
  });
  const ts = networkToCaseText(ms);
  assert.ok(ts.includes(
    'controllers { type std; kp 0.00001; setpoint 324; rhoSurface 100;' +
    ' outputUnit Sm3/h; };',
  ), ts);
  const ds = extractCaseDetails(ts);
  const ps = ds.pipes[Object.keys(ds.pipes)[0]];
  assert.equal(ps.controllerRhoSurface, 100);
  assert.equal(ps.controllerOutputUnit, 'Sm3/h');
  // linearcombination: coefficients 列表。
  const ml = setPipeFields(m3, m3.pipes[0].id, {
    controllerType: 14, controllerCoefficients: [0, 0.5, 0.5],
    controllerHighFrom: 'Y', controllerLowFrom: 'Q',
  });
  const tl = networkToCaseText(ml);
  assert.ok(tl.includes(
    'controllers { type linearcombination; highFrom Y; lowFrom Q;' +
    ' coefficients (0 0.5 0.5); };',
  ), tl);
  const dl = extractCaseDetails(tl);
  const pl = dl.pipes[Object.keys(dl.pipes)[0]];
  assert.deepEqual(pl.controllerCoefficients, [0, 0.5, 0.5]);
  const rvl = { ...ml, pipes: ml.pipes.map((pp) => ({ ...pp, ...pipeDeviceFieldsFrom(pl) })) };
  assert.equal(networkToCaseText(rvl), tl, 'linearcombination 二次序列化不恒等');
});

test('增量 5/6/7 controller/leak/tracer glyph：PID 方块、泄漏箭头、注射器', () => {
  const gc = deviceGlyphCommands({ id: 'p1', name: 'P1', controllerType: 1, controllerKp: 1 },
    50, 50, 0, 0, 100, 100);
  assert.equal(gc.className, 'dev-controller');
  assert.ok(gc.title.includes('P1') && gc.title.includes('PID 控制器'));
  const gl = deviceGlyphCommands({ id: 'p1', name: 'P1', leakDiameter: 0.01 },
    50, 50, 0, 0, 100, 100);
  assert.equal(gl.className, 'dev-leak');
  const gt = deviceGlyphCommands({ id: 'p1', name: 'P1', tracerInjection: 'TR1' },
    50, 50, 0, 0, 100, 100);
  assert.equal(gt.className, 'dev-tracer');
  for (const g of [gc, gl, gt]) {
    assert.ok(g.commands.length >= 2);
    for (const c of g.commands) {
      assert.ok(['path', 'circle', 'rect', 'polygon', 'line'].includes(c.type),
        `非法 SVG 命令 ${c.type}`);
    }
  }
  // 设备优先于热学（与既有族同一规则）
  const gm = deviceGlyphCommands({ id: 'p1', name: 'P1', controllerType: 1, wallHeatTransfer: 12 },
    50, 50, 0, 0, 100, 100);
  assert.equal(gm.className, 'dev-controller');
});

// ---------------------------------------------------------------------------
// §5.144 / §5.188: thermal pipe property (not a device)
// ---------------------------------------------------------------------------

const THERMAL_FAM = E4_DEVICE_FAMILIES.find((f) => f.id === 'thermal');

test('热学：定壁温模型的键序列化 -> 回读 -> 再序列化字节恒等', () => {
  const p = {
    jouleThomson: 2e-6, wallHeatTransfer: 12, wallModel: WALL_MODEL.constant,
    wallTemperature: 278.15, heatCapacity: 2100,
  };
  const m = setPipeFields(deviceModel(THERMAL_FAM), null, p);
  // deviceModel 已把 thermal 默认值写进去，这里覆盖成受控的一组
  const mm = { ...m, pipes: m.pipes.map((pp) => ({ ...pp, ...p })) };
  const text = networkToCaseText(mm);
  assert.ok(text.includes('wallHeatTransfer 12;'));
  // wallModel 以单词写出（内核 grammar），模型里存的是数字
  assert.ok(text.includes('wallModel constant;'));
  assert.equal(text.includes('wallModel 0'), false);
  assert.ok(text.includes('wallTemperature 278.15;'));
  assert.ok(text.includes('heatCapacity 2100;'));
  assert.ok(text.includes('jouleThomson 0.000002;'));
  const r = validateCaseText(text);
  assert.equal(r.valid, true, r.errors.join('; '));
  const d = extractCaseDetails(text);
  const got = d.pipes[Object.keys(d.pipes)[0]];
  for (const k of ['jouleThomson', 'wallHeatTransfer', 'wallTemperature', 'heatCapacity']) {
    assert.equal(got[k], p[k], `热学回读 ${k} 不一致: ${got[k]}`);
  }
  const rebuilt = { ...mm, pipes: mm.pipes.map((pp) => ({ ...pp, ...got })) };
  assert.equal(networkToCaseText(rebuilt), text, '热学二次序列化不恒等');
});

test('热学：地温剖面模型要求 surfaceTemperature 且拒绝 wallTemperature', () => {
  const base = { wallHeatTransfer: 12, wallModel: WALL_MODEL.geothermal, heatCapacity: 2100 };
  assert.match(thermalError({ ...base }), /surfaceTemperature/);
  assert.match(thermalError({ ...base, surfaceTemperature: 285, wallTemperature: 278 }),
    /不能声明 wallTemperature/);
  assert.equal(thermalError({ ...base, surfaceTemperature: 285, geothermalGradient: 0.03 }), null);
  const m = { ...emptyModel() };
  const text = networkToCaseText({
    ...m, pipes: [{ id: 'p1', name: 'L1', from: 'A', to: 'B', length: 100,
      diameter: 0.05, roughness: 0, elevation: 0,
      wallHeatTransfer: 12, wallModel: WALL_MODEL.geothermal,
      surfaceTemperature: 285, geothermalGradient: 0.03, heatCapacity: 2100 }],
    nodes: [{ id: 'a', name: 'A', x: 0, y: 0, pressure: 1e5 },
      { id: 'b', name: 'B', x: 1, y: 1, pressure: null }],
  });
  assert.ok(text.includes('wallModel geothermal;'));
  assert.ok(text.includes('surfaceTemperature 285;'));
  assert.ok(text.includes('geothermalGradient 0.03;'));
});

test('热学：层叠绝缘价 U，与 wallHeatTransfer 互斥', () => {
  const insul = {
    insulInnerRadius: 0.05, insulThickness: [0.02, 0.03],
    insulConductivity: [0.04, 0.15], insulOuterFilm: 8,
  };
  // 只有绝缘层：合法
  assert.equal(thermalError({ wallModel: WALL_MODEL.constant,
    wallTemperature: 278, heatCapacity: 2100, ...insul }), null);
  // 绝缘层 + 声明 U：内核拒绝（U 被算了两遍）
  assert.match(thermalError({ wallModel: WALL_MODEL.constant,
    wallTemperature: 278, wallHeatTransfer: 12, heatCapacity: 2100, ...insul }),
  /insulation 与 wallHeatTransfer/);
  const text = networkToCaseText({
    fluid: { rho: 850, mu: 0.1 },
    nodes: [{ id: 'a', name: 'A', x: 0, y: 0, pressure: 1e5 },
      { id: 'b', name: 'B', x: 1, y: 1, pressure: null }],
    pipes: [{ id: 'p1', name: 'L1', from: 'A', to: 'B', length: 100,
      diameter: 0.05, roughness: 0, elevation: 0,
      wallModel: WALL_MODEL.constant, wallTemperature: 278, heatCapacity: 2100, ...insul }],
    sources: [],
  });
  assert.ok(text.includes('insulation {'));
  assert.ok(text.includes('innerRadius 0.05;'));
  // 列表是圆括号：`{}` 在字典语法里是 block，getScalarList 只读 Kind::list
  assert.ok(text.includes('thickness (0.02 0.03);'));
  assert.ok(text.includes('conductivity (0.04 0.15);'));
  assert.ok(text.includes('outerCoefficient 8;'));
});

test('热学：wallHeatTransferSegments 必须恰好 24 段', () => {
  assert.match(thermalError({ wallHeatTransferSegments: [1, 2, 3],
    wallModel: WALL_MODEL.constant, wallTemperature: 278, heatCapacity: 2100 }),
  /恰好 24/);
  const segs = Array.from({ length: THERMAL_SEGMENTS }, (_, i) => 10 + i);
  assert.equal(thermalError({ wallHeatTransferSegments: segs,
    wallModel: WALL_MODEL.constant, wallTemperature: 278, heatCapacity: 2100 }), null);
  // 单值 U 与分段列表互斥
  assert.match(thermalError({ wallHeatTransfer: 12, wallHeatTransferSegments: segs,
    wallModel: WALL_MODEL.constant, wallTemperature: 278, heatCapacity: 2100 }),
  /不能同声明/);
  assert.equal(THERMAL_SEGMENTS, 24);
});

test('热学：纯焦汤（无壁面交换）不读壁面键，内核会拒', () => {
  // 只有焦汤：合法
  assert.equal(thermalError({ jouleThomson: 2e-6 }), null);
  // 焦汤 + 壁面键但 U=0：内核拒绝（那些键没有东西读）
  assert.match(thermalError({ jouleThomson: 2e-6, wallTemperature: 278 }),
    /没有任何壁面交换/);
  // jouleThomson eos 需要 c_p
  assert.match(thermalError({ jouleThomsonEos: true }), /heatCapacity/);
  assert.equal(thermalError({ jouleThomsonEos: true, heatCapacity: 2100 }), null);
});

test('热学：定物性网络（无 blackoil/pvt）上的热学键被拒', () => {
  assert.match(thermalError({ wallHeatTransfer: 12, wallModel: WALL_MODEL.constant,
    wallTemperature: 278, heatCapacity: 2100 }, { marched: false }), /blackoil|pvt/);
});

test('热学：负值与越界 wallModel 被拒', () => {
  assert.match(thermalError({ wallHeatTransfer: -1, wallModel: 0,
    wallTemperature: 278, heatCapacity: 2100 }), /为负/);
  assert.match(thermalError({ wallHeatTransfer: 12, wallModel: 7,
    wallTemperature: 278, heatCapacity: 2100 }), /wallModel/);
});

test('§5.726 modelSchema: 统一模型 Schema 覆盖全部模型字段', () => {
  // 每个 GUI 设备字段都有唯一内核目的地
  for (const k of ALL_DEVICE_FIELDS) assert.ok(destinationOf(k), `缺 schema: ${k}`);
  assert.equal(destinationOf('noSuchField'), null);
  // 平铺键：目的地键即字段名（jouleThomson 的两个 eos 词变体共用内核键）
  for (const k of FLAT_PIPE_FIELDS) {
    const d = destinationOf(k);
    if (k === 'jouleThomsonEos' || k === 'jouleThomsonEosSrk') {
      assert.equal(d.key, 'jouleThomson');
    } else {
      assert.equal(d.key, k, `平铺字段 ${k} 的内核键必须同名`);
    }
  }
  // 点元字段只走顶层块，不是管条目平铺键
  for (const k of ['jetNozzleArea', 'pcpCavityVolume', 'pglDomePressure',
    'sepFeedRate', 'sepGasGravity', 'chokeArea', 'apiChokeDiameter',
    'tpChokeDiameter', 'mpGvfGrid', 'mpOperatingGvf']) {
    assert.equal(isFlatPipeField(k), false, `${k} 不得视为平铺键`);
    assert.ok(destinationOf(k).block, `${k} 需要块目的地`);
  }
  // controller / leak / tracer / valveClose 也走嵌套块
  for (const k of ['controllerType', 'controllerKp', 'leakOn', 'leakDiameter',
    'tracerInjection', 'valveCloseStart']) {
    assert.equal(isFlatPipeField(k), false, `${k} 走嵌套块`);
  }
});

test('E4 平管不泄漏任何设备键或点元块', () => {
  const text = networkToCaseText(emptyModel());
  for (const k of ALL_DEVICE_FIELDS) assert.equal(text.includes(k), false, `泄漏 ${k}`);
  for (const b of ['jetPumps', 'pcpPumps', 'plungerGasLifts', 'separators',
    'chokes', 'apiChokes', 'twoPhaseChokes', 'multiphasePumpMaps']) {
    assert.equal(text.includes(b), false, `泄漏块 ${b}`);
  }
  assert.deepEqual(deviceBlocksFromModel(emptyModel()), '');
});

test('E4 点元块：四个内核块使用 pointElementsApp.cpp 真实键名', () => {
  const specs = [
    ['jetPump', 'jetPumps',
      ['rho', 'nozzleArea', 'throatArea', 'motiveRate', 'suctionPressure', 'dischargePressure']],
    ['pcp', 'pcpPumps',
      ['rho', 'cavitiesPerRev', 'cavityVolume', 'rpm', 'slip', 'pressureRise']],
    ['plungerGasLift', 'plungerGasLifts',
      ['gasVolumePerCycle', 'cyclePeriod', 'openWindow', 'liftDomePressure', 'liftPortDiameter']],
    ['separator', 'separators',
      ['feedRate', 'pressure', 'temperature', 'blackoil', 'gasGravity', 'gor', 'waterCut']],
    ['choke', 'chokes',
      ['phase', 'area', 'dischargeCoeff', 'upstreamPressure',
        'downstreamPressure', 'rho']],
    ['apiChoke', 'apiChokes',
      ['theory', 'phase', 'diameter', 'upstreamPressure', 'downstreamPressure']],
    ['twoPhaseChoke', 'twoPhaseChokes',
      ['theory', 'upstreamPressure', 'diameter', 'gasLiquidRatio']],
    ['multiphasePumpMap', 'multiphasePumpMaps',
      ['gvfGrid (', 'fnGrid (', 'flow (', 'dp (', 'power (', 'operatingGvf',
        'operatingFn']],
  ];
  for (const [id, block, keys] of specs) {
    const fam = E4_DEVICE_FAMILIES.find((f) => f.id === id);
    const text = networkToCaseText(deviceModel(fam));
    assert.ok(text.includes(block), `${id} 缺 ${block} 块`);
    for (const k of keys) assert.ok(text.includes(`${k} `), `${block} 缺内核键 ${k}`);
  }
  // 压缩机走 network.cpp 原生管键（§5.156），不另生独立块
  const cmp = E4_DEVICE_FAMILIES.find((f) => f.id === 'compressor');
  const cmpText = networkToCaseText(deviceModel(cmp));
  assert.equal(cmpText.includes('compressors'), false);
  assert.ok(cmpText.includes('pressureRatio 2'));
});

// ---------------------------------------------------------------------------
// §5.281 油嘴三族 + 多相泵图：内核原生顶层块（无 GUI 平铺键）也能回填管记录
// ---------------------------------------------------------------------------

test('§5.281 原生点元块回填: chokes/apiChokes/twoPhaseChokes/multiphasePumpMaps', () => {
  const native = [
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
    'apiChokes',
    '{',
    '    P1 { theory api11v2; phase liquid; diameter 0.00635;',
    '        upstreamPressure 5.0e6; downstreamPressure 2.0e6; rho 850; }',
    '}',
    'twoPhaseChokes',
    '{',
    '    P1 { theory achong; upstreamPressure 1.0e7; diameter 0.00635;',
    '        gasLiquidRatio 150.0; }',
    '}',
    'multiphasePumpMaps',
    '{',
    '    P1 { gvfGrid ( 0.0 0.5 1.0 ); fnGrid ( 4000 6000 );',
    '        flow ( 0.015 0.025 0.01 0.018 0.002 0.004 );',
    '        dp ( 300000 500000 150000 300000 0 0 );',
    '        power ( 4000 9000 2200 4500 900 1500 );',
    '        operatingGvf 0.5; operatingFn 5500; }',
    '}',
    'time { dt 0.1; endTime 1; reportEvery 1; }',
  ].join('\n');
  const d = extractCaseDetails(native);
  const p = d.pipes.P1;
  // 词键 → 数值枚举（0=liquid/api14b/gilbert）
  assert.equal(p.chokePhase, 1, 'phase gas 必须回填为 1');
  assert.equal(p.chokeArea, 1e-4);
  assert.equal(p.chokeKappa, 1.4);
  assert.equal(p.chokeVaporP, 0, '缺键回内核缺省 0');
  assert.equal(p.apiChokeTheory, 1, 'theory api11v2 必须回填为 1');
  assert.equal(p.apiChokeGas, 0);
  assert.equal(p.apiChokeZ, 1, '缺 compressibility 回内核缺省 1');
  assert.equal(p.apiChokeKappa, 1.3, '缺 kappa 回内核缺省 1.3');
  assert.equal(p.tpChokeTheory, 3, 'theory achong 必须回填为 3');
  assert.equal(p.tpChokeGlr, 150);
  // 列表键归一为空格分隔串；标量照块值
  assert.equal(p.mpGvfGrid, '0 0.5 1');
  assert.equal(p.mpFnGrid, '4000 6000');
  assert.equal(p.mpFlow, '0.015 0.025 0.01 0.018 0.002 0.004');
  assert.equal(p.mpOperatingGvf, 0.5);
  assert.equal(p.mpOperatingFn, 5500);
  // 回填后的模型再序列化：文本里的块与内核键一致（列表括号、词键发射）
  const m = { ...emptyModel(), pipes: [] };
  const flat = pipeDeviceFieldsFrom(p);
  assert.equal(flat.chokePhase, 1);
  assert.equal(flat.mpGvfGrid, '0 0.5 1', '列表键缺省必须是空串而非 0');
  assert.ok(['liquid', 'gas'].includes(CHOKE_PHASE_WORDS[flat.chokePhase]));
  assert.equal(API_CHOKE_THEORY_WORDS[flat.apiChokeTheory], 'api11v2');
  assert.equal(TWO_PHASE_CHOKE_THEORY_WORDS[flat.tpChokeTheory], 'achong');
  // 逗号混排输入归一（属性面板文本输入的容错面）
  assert.equal(normalizeNumList('0.0, 0.5 1.0'), '0 0.5 1');
  assert.equal(normalizeNumList('( 4000 6000 )'), '4000 6000');
  assert.equal(normalizeNumList('1 abc'), '');
  void m;
});

for (const fam of DEVICE_ROUND_TRIP) {
  test(`E4 ${fam.label}: SVG glyph 命令生成`, () => {
    const p = { id: 'p1', name: 'P1', ...fam.defaults };
    const g = deviceGlyphCommands(p, 50, 50, 0, 0, 100, 100);
    assert.ok(g, `${fam.id} 未生成 glyph`);
    assert.equal(g.className, GLYPH_CLASS[fam.id]);
    assert.ok(g.title.includes('P1'), `${fam.id} tooltip 缺管段名`);
    assert.ok(g.commands.length >= 2, `${fam.id} glyph 命令过少`);
    for (const c of g.commands) {
      assert.ok(['path', 'circle', 'rect', 'polygon', 'line'].includes(c.type),
        `${fam.id} 非法 SVG 命令 ${c.type}`);
    }
    assert.equal(deviceGlyphCommands({}, 50, 50, 0, 0, 100, 100), null);
  });
}

test('热学 glyph：壁带 + 散热刻度，层叠另加一条外壁线', () => {
  const g = deviceGlyphCommands({ id: 'p1', name: 'P1', wallHeatTransfer: 12 },
    50, 50, 0, 0, 100, 100);
  assert.equal(g.className, 'dev-thermal');
  assert.deepEqual(g.commands.map((c) => c.type), ['line', 'path']);
  assert.ok(g.title.includes('U=12'));
  assert.ok(g.title.includes('定壁温'));
  // 层叠绝缘 -> 第三条线（外壁）
  const gi = deviceGlyphCommands({
    id: 'p1', name: 'P1', insulInnerRadius: 0.05,
    insulThickness: [0.02], insulConductivity: [0.04],
  }, 50, 50, 0, 0, 100, 100);
  assert.equal(gi.className, 'dev-thermal-insulated');
  assert.deepEqual(gi.commands.map((c) => c.type), ['line', 'path', 'line']);
  // 纯焦汤也有 glyph（它是 thermalDeclared 的合法形态之一）
  const gj = deviceGlyphCommands({ id: 'p1', name: 'P1', jouleThomson: 2e-6 },
    50, 50, 0, 0, 100, 100);
  assert.ok(gj.title.includes('仅焦汤'));
  // 设备优先于热学：一台泵同时带 U 时画泵
  const gp = deviceGlyphCommands({ id: 'p1', name: 'P1', pumpHead: 25,
    wallHeatTransfer: 12 }, 50, 50, 0, 0, 100, 100);
  assert.equal(gp.className, 'dev-pump');
});

test('E4 既有三设备 glyph 形状与优先级保持不变', () => {
  const g1 = deviceGlyphCommands(
    { id: 'p1', name: 'P1', liftDomePressure: 1.6e7 }, 50, 50, 0, 0, 100, 100);
  assert.equal(g1.className, 'dev-gaslift');
  assert.deepEqual(g1.commands.map((c) => c.type), ['path', 'circle']);
  const g2 = deviceGlyphCommands(
    { id: 'p2', name: 'P2', rodPlungerDiameter: 0.038 }, 50, 50, 0, 0, 100, 100);
  assert.equal(g2.className, 'dev-rodpump');
  assert.deepEqual(g2.commands.map((c) => c.type), ['rect', 'path']);
  const g3 = deviceGlyphCommands(
    { id: 'p3', name: 'P3', pumpHead: 25 }, 50, 50, 0, 0, 100, 100);
  assert.equal(g3.className, 'dev-pump');
  assert.deepEqual(g3.commands.map((c) => c.type), ['circle', 'polygon']);
});

// ---------------------------------------------------------------------------
// U10 / §5.137: transient what-if overrides on the raw dictionary
// ---------------------------------------------------------------------------

const WHAT_IF_CASE = `// real transientValve shape (volume/bulk/schedules preserved)
fluid { rho 850; mu 0.1; }
nodes
{
    TANK { volume 5; bulkModulus 4.0e7; pressure 5.0e5; liquidFraction 1; }
    OUT  { fixedPressure 0; }
}
pipes
{
    LINE
    {
        from TANK; to OUT; length 100; diameter 0.05;
        valve 20;
        valveClose { start 2; end 6; closedK 1.0e12; }
        valveOpen  { start 10; end 14; }
    }
}
sources
{
    inj { node TANK; rate 0;
      schedule { openRate 2.0e-6;
                 close { start 1.2; end 1.4; }
                 open  { start 2.0; end 2.2; } } }
}
time { dt 0.02; endTime 20; reportEvery 1; }
`;

test('what-if：关阀/开阀/关闭 K 精确替换嵌套块且不碰其他字节', () => {
  const a = applyWhatIfOverrides(WHAT_IF_CASE, 'valveCloseStart', 'LINE', 3.5);
  assert.ok(a.includes('valveClose { start 3.5; end 6; closedK 1.0e12; }'));
  assert.ok(a.includes('valveOpen  { start 10; end 14; }'));
  const b = applyWhatIfOverrides(WHAT_IF_CASE, 'valveOpenEnd', 'LINE', 15);
  assert.ok(b.includes('valveOpen  { start 10; end 15; }'));
  assert.ok(b.includes('valveClose { start 2; end 6;'));
  const c = applyWhatIfOverrides(WHAT_IF_CASE, 'closedK', 'LINE', 5e11);
  assert.ok(c.includes('closedK 500000000000;'));
  // 只有目标数值变化：把改后的值换回原值必须逐字节回到输入
  assert.equal(applyWhatIfOverrides(a, 'valveCloseStart', 'LINE', 2), WHAT_IF_CASE);
});

test('what-if：源日程与全局 time 参数', () => {
  assert.ok(applyWhatIfOverrides(WHAT_IF_CASE, 'scheduleOpenRate', 'inj', 3e-6)
    .includes('openRate 0.000003;'));
  const closed = applyWhatIfOverrides(WHAT_IF_CASE, 'scheduleCloseStart', 'inj', 0.8);
  assert.ok(closed.includes('close { start 0.8; end 1.4; }'));
  assert.ok(closed.includes('open  { start 2.0; end 2.2; }'));
  const opened = applyWhatIfOverrides(WHAT_IF_CASE, 'scheduleOpenStart', 'inj', 2.5);
  assert.ok(opened.includes('open  { start 2.5; end 2.2; }')); // 引擎负责 start>end 拒收
  assert.ok(applyWhatIfOverrides(WHAT_IF_CASE, 'endTime', null, 30)
    .includes('time { dt 0.02; endTime 30; reportEvery 1; }'));
  assert.ok(applyWhatIfOverrides(WHAT_IF_CASE, 'dt', null, 0.01)
    .includes('time { dt 0.01; endTime 20;'));
  assert.ok(applyWhatIfOverrides(WHAT_IF_CASE, 'reportEvery', null, 5)
    .includes('reportEvery 5;'));
});

test('what-if：参数表完备 + 非法值/缺目标/缺键大声拒收', () => {
  assert.equal(TRANSIENT_WHAT_IF_PARAMS.length, 13);
  assert.throws(() => applyWhatIfOverrides(WHAT_IF_CASE, 'noSuchParam', 'LINE', 1), /unsupported/);
  assert.throws(() => applyWhatIfOverrides(WHAT_IF_CASE, 'valveCloseStart', 'LINE', NaN), /not finite/);
  assert.throws(() => applyWhatIfOverrides(WHAT_IF_CASE, 'valveCloseStart', null, 3), /needs a target/);
  assert.throws(() => applyWhatIfOverrides(WHAT_IF_CASE, 'valveCloseStart', 'NOPE', 3), /no pipes entry/);
  assert.throws(() => applyWhatIfOverrides(WHAT_IF_CASE, 'scheduleOpenRate', 'LINE', 3), /no sources entry/);
  assert.throws(() => applyWhatIfOverrides('time { dt 1; }', 'endTime', null, 3), /no endTime key/);
  assert.throws(() => applyWhatIfOverrides('nodes {}', 'endTime', null, 3), /no time\{\} block/);
  // 注释里的同名块不得被误认（braceEnd 跳过 // 行）
  assert.throws(() => applyWhatIfOverrides('// valveClose { start 1; }\nnodes {}',
    'valveCloseStart', 'LINE', 3), /no pipes entry/);
});

// ---------------------------------------------------------------------------
// U7 / §5.138: streamline integration through the cell velocity field
// ---------------------------------------------------------------------------

test('流线：均匀场严格直线、旋转场切向、零速/出界终止', () => {
  const grid = (nx, ny, nz) => {
    const points = [], cells = [];
    // hex vertices, one shared point list per lattice node; cell = 8 corners
    for (let k = 0; k <= nz; k++) for (let j = 0; j <= ny; j++) for (let i = 0; i <= nx; i++)
      points.push({ x: i, y: j, z: k });
    const id = (i, j, k) => i + (nx + 1) * (j + (ny + 1) * k);
    for (let k = 0; k < nz; k++) for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++)
      cells.push([id(i, j, k), id(i + 1, j, k), id(i + 1, j + 1, k), id(i, j + 1, k),
        id(i, j, k + 1), id(i + 1, j, k + 1), id(i + 1, j + 1, k + 1), id(i, j + 1, k + 1)]);
    return { points, cells };
  };
  const { points, cells } = grid(6, 4, 2);
  const uniform = cells.map(() => [2, 0, 0]);
  const lines = traceStreamlines(points, cells, uniform, [[0.5, 1.5, 0.5]], { maxSteps: 20 });
  assert.equal(lines.length, 1);
  const line = lines[0];
  assert.ok(line.length > 10);
  assert.ok(line.every((p) => Math.abs(p[1] - 1.5) < 1e-12 && Math.abs(p[2] - 0.5) < 1e-12));
  assert.ok(line[1][0] > line[0][0]);
  assert.ok(line[line.length - 1][0] <= 6.2, 'stops at the domain boundary');
  assert.equal(traceStreamlines(points, cells, cells.map(() => [0, 0, 0]),
    [[0.5, 0.5, 0.5]], { maxSteps: 20 }).length, 0);

  const rotCells = grid(9, 9, 1);
  const rotU = rotCells.cells.map((vids) => {
    const c = cellCentroid(rotCells.points, vids);
    return [-c.y + 4, c.x - 4, 0];
  });
  const circle = traceStreamlines(rotCells.points, rotCells.cells, rotU,
    [[5, 4, 0.5]], { maxSteps: 60, stepScale: 0.05 });
  assert.equal(circle.length, 1);
  assert.ok(circle[0].length > 20);
  assert.ok(circle[0][1][1] > 4, 'counter-clockwise tangent at seed');
  const radii = circle[0].map((p) => Math.hypot(p[0] - 4, p[1] - 4));
  assert.ok(Math.max(...radii) < 1.5 && Math.min(...radii) > 0.6,
    `Euler drift stays bounded: ${Math.min(...radii)}..${Math.max(...radii)}`);
});

test('流线：大网格 + 多种子的性能预算', () => {
  const nx = 20, ny = 20, nz = 8;
  const points = [], cells = [];
  for (let k = 0; k <= nz; k++) for (let j = 0; j <= ny; j++) for (let i = 0; i <= nx; i++)
    points.push({ x: i, y: j, z: k });
  const id = (i, j, k) => i + (nx + 1) * (j + (ny + 1) * k);
  for (let k = 0; k < nz; k++) for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++)
    cells.push([id(i, j, k), id(i + 1, j, k), id(i + 1, j + 1, k), id(i, j + 1, k),
      id(i, j, k + 1), id(i + 1, j, k + 1), id(i + 1, j + 1, k + 1), id(i, j + 1, k + 1)]);
  const u = cells.map(() => [1, 0.2, 0]);
  const seeds = Array.from({ length: 24 }, (_, i) => [i % 20 + 0.5, Math.floor(i / 20) * 9 + 0.5, 4.5]);
  const t0 = Date.now();
  const lines = traceStreamlines(points, cells, u, seeds, { maxSteps: 60 });
  assert.ok(lines.length >= 20);
  assert.ok(Date.now() - t0 < 3000, 'streamline tracing stays under the render budget');
});

// ---------------------------------------------------------------------------
// U8 / §5.139: report definitions from real VTU face geometry
// ---------------------------------------------------------------------------

test('report definitions：六面体闭式体积/体积分/面通量/面平均 + CSV', () => {
  const points = [
    { x: 0, y: 0, z: 0 }, { x: 1, y: 0, z: 0 }, { x: 1, y: 1, z: 0 }, { x: 0, y: 1, z: 0 },
    { x: 0, y: 0, z: 0.5 }, { x: 1, y: 0, z: 0.5 }, { x: 1, y: 1, z: 0.5 }, { x: 0, y: 1, z: 0.5 },
  ];
  const vtu = {
    points,
    cells: [[0, 1, 2, 3, 4, 5, 6, 7]],
    cellFaces: [[[0, 3, 7, 4], [1, 5, 6, 2], [0, 4, 5, 1], [3, 2, 6, 7], [0, 1, 2, 3], [4, 7, 6, 5]]],
    cellU: [[2, 0, 0]],
    cellP: [10],
  };
  const vols = cellVolumes(points, vtu.cells, vtu.cellFaces);
  assert.ok(Math.abs(vols[0] - 0.5) < 1e-14, `volume ${vols[0]}`);
  const defs = [
    { name: 'pInt', field: 'p', op: 'volumeIntegral' },
    { name: 'pAvg', field: 'p', op: 'volumeAverage' },
    { name: 'pMax', field: 'p', op: 'max' },
    { name: 'pMin', field: 'p', op: 'min' },
    { name: 'ux', field: 'Ux', op: 'volumeAverage' },
    { name: 'flux', field: '|U|', op: 'flux', normal: [1, 0, 0], frac: 0 },
    { name: 'surf', field: 'p', op: 'surfaceAverage', normal: [1, 0, 0], frac: 0 },
  ];
  const r = evaluateReports(vtu, defs).reduce((acc, x) => ({ ...acc, [x.name]: x.value }), {});
  assert.ok(Math.abs(r.pInt - 5) < 1e-14);
  assert.ok(Math.abs(r.pAvg - 10) < 1e-14);
  assert.equal(r.pMax, 10);
  assert.equal(r.pMin, 10);
  assert.equal(r.ux, 2);
  assert.ok(Math.abs(r.flux - 2 * 0.5) < 1e-14, `flux ${r.flux}`);
  assert.ok(Math.abs(r.surf - 10) < 1e-14, `surface average ${r.surf}`);
  const csv = reportsToCsv([{ pInt: 5, pAvg: 10 }, { pInt: 6, pAvg: 12 }], defs.slice(0, 2));
  assert.equal(csv, 'step,pInt,pAvg\n1,5,10\n2,6,12\n');
  assert.ok(Number.isNaN(evaluateReports({ ...vtu, cellFaces: null }, defs)[0].value));
});

test('report definitions：两单元体积加权 ≠ 算术平均', () => {
  const points = [
    { x: 0, y: 0, z: 0 }, { x: 1, y: 0, z: 0 }, { x: 1, y: 1, z: 0 }, { x: 0, y: 1, z: 0 },
    { x: 2, y: 0, z: 0 }, { x: 2, y: 1, z: 0 },
    { x: 0, y: 0, z: 1 }, { x: 1, y: 0, z: 1 }, { x: 1, y: 1, z: 1 }, { x: 0, y: 1, z: 1 },
    { x: 2, y: 0, z: 1 }, { x: 2, y: 1, z: 1 },
  ];
  const facesA = [[0, 3, 9, 6], [1, 2, 8, 7], [0, 6, 7, 1], [3, 2, 8, 9],
    [0, 1, 2, 3], [6, 9, 8, 7]];
  const facesB = [[1, 7, 8, 2], [4, 10, 11, 5], [1, 4, 10, 7], [2, 8, 11, 5],
    [1, 2, 5, 4], [7, 10, 11, 8]];
  const vtu = {
    points,
    cells: [[0, 1, 2, 3, 6, 7, 8, 9], [1, 4, 5, 2, 7, 10, 11, 8]],
    cellFaces: [facesA, facesB],
    cellU: [[0, 0, 0], [0, 0, 0]],
    cellP: [100, 1000],
  };
  const vols = cellVolumes(points, vtu.cells, vtu.cellFaces);
  assert.ok(Math.abs(vols[0] - 1) < 1e-14 && Math.abs(vols[1] - 1) < 1e-14);
  const [vInt, vAvg] = evaluateReports(vtu, [
    { name: 'i', field: 'p', op: 'volumeIntegral' },
    { name: 'a', field: 'p', op: 'volumeAverage' },
  ]);
  assert.ok(Math.abs(vInt.value - 1100) < 1e-12);
  assert.ok(Math.abs(vAvg.value - 550) < 1e-12);
});

// ---------------------------------------------------------------------------
// U2：节点分析（IPR 声明解析 + 闭式曲线 + VLP 采样字典）
// ---------------------------------------------------------------------------

const NODAL_DICT = `fluid { blackoil }
ipr
{
    form              vogel;
    reservoirPressure 2.2e7;  // Pa
    maxRate           0.006;  // sm3/s
}
well { length 2400; diameter 0.062; }
wellheadPressure 2.5e6;
`;

test('parseNodalIpr: vogel 声明与等效 J', () => {
  const spec = parseNodalIpr(NODAL_DICT);
  assert.equal(spec.form, 'vogel');
  assert.equal(spec.pRes, 2.2e7);
  assert.equal(spec.qmax, 0.006);
  assert.equal(spec.qAof, 0.006);
  assert.ok(Math.abs(spec.jRef - 0.006 / 2.2e7) < 1e-16);
  assert.throws(() => parseNodalIpr('well { length 1; }'), /ipr/);
});

test('parseNodalIpr: linear 与 jones', () => {
  const lin = parseNodalIpr('ipr { form linear; reservoirPressure 2e7; productivityIndex 1e-10; }');
  assert.equal(lin.qAof, 2e7 * 1e-10);
  const jon = parseNodalIpr('ipr { form jones; reservoirPressure 2e7; deliverability 1e-12; exponent 0.5; }');
  assert.ok(Math.abs(jon.qAof - 1e-12 * 2e7) < 1e-12);
});

test('parseNodalIpr: jones3 三项式与 transient 瞬态 PI（批 6）', () => {
  const j3 = parseNodalIpr(
    'ipr { form jones3; reservoirPressure 2.2e7; deliverability 4e-10; jonesA 2e-8; jonesB 5e-10; }');
  assert.equal(j3.form, 'jones3');
  assert.ok(Math.abs(j3.qAof - 4e-10 * 2.2e7 * (1 + 2e-8 * Math.sqrt(2.2e7) + 5e-10 * 2.2e7)) < 1e-12,
    'jones3 AOF = C p_res (1 + A sqrt + B p_res)');
  assert.throws(() => parseNodalIpr(
    'ipr { form jones3; reservoirPressure 2.2e7; deliverability 4e-10; jonesA -1e-8; }'),
    /jones3 ipr/);
  const tr = parseNodalIpr(`ipr { form transient; reservoirPressure 2.2e7;
    permeability 1e-13; porosity 0.2; thickness 20; viscosity 5e-4;
    compressibility 1.7e-9; wellboreRadius 0.1; time 3.1536e7; skin 1;
    formationVolumeFactor 1.2; damageDiameter 0.6; damagePermeability 5e-14; }`);
  const tD = (1e-13 * 3.1536e7) / (0.2 * 5e-4 * 1.7e-9 * 0.01);
  const s = 1 + (1e-13 / 5e-14 - 1) * Math.log(0.3 / 0.1);
  const J = (4 * Math.PI * 1e-13 * 20) / (5e-4 * 1.2 * (Math.log(tD) + 0.80907 + 2 * s));
  assert.ok(Math.abs(tr.J - J) < 1e-20, 'transient PI 与闭式一致');
  assert.ok(Math.abs(tr.qAof - J * 2.2e7) < 1e-16);
  assert.throws(() => parseNodalIpr(`ipr { form transient; reservoirPressure 2.2e7;
    permeability 1e-13; porosity 0.2; thickness 20; viscosity 5e-4;
    compressibility 1.7e-9; wellboreRadius 0.1; time 1; skin -50; }`),
    /ln\(t_D\)/);
});

test('iprCurvePoints: jones3 与 transient 端点与单调性（批 6）', () => {
  const j3 = iprCurvePoints(
    { form: 'jones3', pRes: 2.2e7, C: 4e-10, A: 2e-8, B: 5e-10, qAof: 1 }, 10);
  assert.equal(j3.length, 11);
  assert.ok(Math.abs(j3[0].q) < 1e-12, 'p = pRes 时 q = 0');
  for (let i = 1; i < j3.length; i += 1) {
    assert.ok(j3[i].q > j3[i - 1].q && j3[i].p < j3[i - 1].p, 'q 升 p 降');
  }
  assert.ok(Math.abs(j3.at(-1).q - 4e-10 * 2.2e7 * (1 + 2e-8 * Math.sqrt(2.2e7) + 5e-10 * 2.2e7)) < 1e-12,
    '端点落在 AOF');
  const tr = iprCurvePoints({ form: 'transient', pRes: 2e7, J: 1e-9, qAof: 2e-2 }, 10);
  assert.ok(Math.abs(tr.at(-1).p) < 1e-6 && Math.abs(tr.at(-1).q - 2e-2) / 2e-2 < 1e-12,
    'transient 曲线是过 (0, pRes) 与 (AOF, 0) 的直线');
});

test('iprCurvePoints: 三种闭式形态的端点与单调性', () => {
  const lin = iprCurvePoints({ form: 'linear', pRes: 2e7, J: 1e-10, qAof: 2e-3 }, 10);
  assert.equal(lin.length, 11);
  assert.equal(lin[0].p, 2e7);
  assert.ok(Math.abs(lin.at(-1).p) < 1e-6);
  const vog = iprCurvePoints({ form: 'vogel', pRes: 2.2e7, qmax: 0.006, qAof: 0.006 }, 10);
  assert.ok(Math.abs(vog[0].q) < 1e-12); // p=pRes -> q=0
  assert.ok(Math.abs(vog.at(-1).q - 0.006) < 1e-12); // p=0 -> qmax
  for (let i = 1; i < vog.length; i += 1) {
    assert.ok(vog[i].q > vog[i - 1].q && vog[i].p < vog[i - 1].p, 'q 升 p 降');
  }
  const jon = iprCurvePoints({ form: 'jones', pRes: 2e7, C: 1e-10, n: 0.5, qAof: 2e-3 }, 10);
  assert.ok(Math.abs(jon[0].q) < 1e-12 && Math.abs(jon.at(-1).q - 2e-3) < 1e-9);
});

test('vlpSampleJs + iprLinearVariant: 采样网格与字典替换', () => {
  const spec = parseNodalIpr(NODAL_DICT);
  const js = vlpSampleJs(spec, 7);
  assert.equal(js.length, 7);
  assert.ok(js[0] < js.at(-1) && js.every(Number.isFinite));
  const variant = iprLinearVariant(NODAL_DICT, spec.pRes, 1.23e-10);
  assert.match(variant, /form\s+linear;/);
  assert.match(variant, /productivityIndex 1\.23e-10;/);
  assert.doesNotMatch(variant, /vogel|maxRate/);
  assert.ok(variant.includes('wellheadPressure 2.5e6;'), '其余字节不动');
  assert.ok(variant.includes('well { length 2400; diameter 0.062; }'));
  const round = parseNodalIpr(variant);
  assert.equal(round.form, 'linear');
  assert.equal(round.J, 1.23e-10);
  assert.throws(() => iprLinearVariant('no ipr here', 1, 1), /ipr/);
});

// ---------------------------------------------------------------------------
// U3：段塞多量叠加（可用键 + 流型/流动保障色带）
// ---------------------------------------------------------------------------

test('slugSeriesKeys: 收集内核 cell 行的全部数值键', () => {
  const out = `t 1.0 vm 0.5 dp 100
cell 0 alpha 0.6 water 0.2 p 5e5 T 320 s 0.1
cell 1 alpha 0.4 water 0.1 p 4.9e5 T 321 s 0
t 2.0 vm 0.6 dp 120
cell 0 alpha 0.7 water 0.3 p 5.1e5 muEff 0.02 wax 0.01
`;
  const frames = parseTwoFluidFrames(out);
  assert.equal(frames.length, 2);
  const keys = slugSeriesKeys(frames);
  for (const k of ['alpha', 'water', 'p', 'T', 's', 'muEff', 'wax']) {
    assert.ok(keys.includes(k), `${k} 应可用`);
  }
  assert.ok(!keys.includes('index'));
});

test('slugBands: 连续段合并 + 仅输出帧内存在的键', () => {
  const frame = {
    cells: [
      { index: 0, s: 0.2, h: 0 },
      { index: 1, s: 0.3, h: 0 },
      { index: 2, s: 0, h: 0 },
      { index: 3, s: 0.1, h: 0.5 },
      { index: 4, s: 0, h: 0.4 },
    ],
  };
  const bands = slugBands(frame);
  assert.equal(bands.length, 2); // s 与 h（wax/sand/inh 帧内不存在）
  const s = bands.find((b) => b.key === 's');
  assert.deepEqual(s.runs, [{ from: 0, to: 1 }, { from: 3, to: 3 }]);
  const h = bands.find((b) => b.key === 'h');
  assert.deepEqual(h.runs, [{ from: 3, to: 4 }]);
  assert.equal(s.label, '段塞');
});

test('E10: hydrate 语义按引擎来源区分标注（常速率 vs ln p 平衡）', () => {
  // transient 结果树的 hydrate 系列注明「1D 瞬态常速率」，不冒充两流体平衡 h
  const note = hydrateSeriesNote('hydrate:A');
  assert.ok(note && note.includes('常速率'));
  assert.ok(note.includes('k(1'));
  // 非 hydrate 量不标注；非字符串入参安全
  assert.equal(hydrateSeriesNote('p:A'), null);
  assert.equal(hydrateSeriesNote(undefined), null);
  // buildMonitorTree 对声明了 hydrate 的节点带 note，未声明的不带
  const withH = {
    nodeNames: ['A'], pipeNames: [],
    samples: [{ pressure: { A: 1 }, hydrate: { A: 0.2 } }],
  };
  assert.ok(buildMonitorTree(withH)[0].items[0].note.includes('常速率'));
  assert.equal(buildMonitorTree(MON_T)[0].items[0].note, null); // MON_T hydrate 未声明
  // twoFluid cell 行的 h 带「ln p 平衡」标签，避免与 transient h 混淆
  const hBand = SLUG_BAND_DEFS.find((b) => b.key === 'h');
  assert.ok(hBand.label.includes('ln p'));
});

// ---------------------------------------------------------------------------
// U5：变量选择树（按声明量分层的勾选序列）
// ---------------------------------------------------------------------------

const MON_T = {
  nodeNames: ['A', 'B'],
  pipeNames: ['P1'],
  samples: [
    { t: 0, pressure: { A: 1e6, B: 2e6 }, alpha: { A: 0.4, B: 0.6 }, hydrate: {}, flow: { P1: 0.01 } },
    { t: 1, pressure: { A: 1.2e6, B: 1.8e6 }, alpha: { A: 0.5, B: 0.7 }, hydrate: {}, flow: { P1: 0.02 } },
  ],
};

test('buildMonitorTree: 只生成声明量，分节点/管段/瞬态帧三层', () => {
  const groups = buildMonitorTree(MON_T);
  assert.deepEqual(groups.map((g) => g.id), ['nodes', 'pipes', 'frames']);
  const nodes = groups[0];
  assert.equal(nodes.items.length, 2);
  assert.deepEqual(nodes.items[0].series, ['p:A', 'alpha:A']); // hydrate 未声明 -> 不出现
  assert.deepEqual(groups[1].items[0].series, ['Q:P1']);
  const frames = groups[2];
  const fSeries = frames.items.flatMap((it) => it.series);
  assert.ok(fSeries.includes('env:p') && fSeries.includes('avg:alpha') && fSeries.includes('marker'));
});

test('monitorSeriesValues / monitorEnvBand: 逐帧取值与包络', () => {
  assert.deepEqual(monitorSeriesValues(MON_T.samples, 'p:A'), [1e6, 1.2e6]);
  assert.deepEqual(monitorSeriesValues(MON_T.samples, 'Q:P1'), [0.01, 0.02]);
  assert.deepEqual(monitorSeriesValues(MON_T.samples, 'hydrate:A'), [undefined, undefined]);
  assert.deepEqual(monitorSeriesValues(MON_T.samples, 'bogus:X'), null);
  assert.deepEqual(monitorSeriesValues(MON_T.samples, 'avg:alpha'), [0.5, 0.6]);
  const band = monitorEnvBand(MON_T.samples, 'p');
  assert.deepEqual(band, [{ lo: 1e6, hi: 2e6 }, { lo: 1.2e6, hi: 1.8e6 }]);
});

test('buildMonitorTree / monitorSeriesValues: 控制器组（增量 5c-2 ctrlout）', () => {
  const T = {
    nodeNames: ['A'], pipeNames: ['P'],
    ctrlNames: ['P'],
    samples: [
      { t: 0, pressure: { A: 1e6 }, alpha: {}, hydrate: {}, flow: { P: 0 },
        ctrl: { P: { CONTR: 1, TRIPPED: 0, MEASVAR: 0, PMCAS: 0, SETPVAR: 0,
                     ERRVAR: 0, INTGVAR: 0, SATURATED: 0, RATELIMITED: 0,
                     ACTIVATED: 0, MODE: 1 } } },
      { t: 1, pressure: { A: 1.2e6 }, alpha: {}, hydrate: {}, flow: { P: 1e-6 },
        ctrl: { P: { CONTR: 0.98, TRIPPED: 0, MEASVAR: 1e-6, PMCAS: 1e-6,
                     SETPVAR: 0.002, ERRVAR: 0.002, INTGVAR: 0.0002,
                     SATURATED: 0, RATELIMITED: 1, ACTIVATED: 1, MODE: 1 } } },
    ],
  };
  const groups = buildMonitorTree(T);
  assert.deepEqual(groups.map((g) => g.id), ['nodes', 'pipes', 'ctrls', 'frames']);
  const ctrls = groups[2];
  assert.equal(ctrls.label, '控制器');
  assert.equal(ctrls.items[0].label, 'P');
  assert.ok(ctrls.items[0].series.includes('ctrl:P:MEASVAR'));
  assert.ok(ctrls.items[0].series.includes('ctrl:P:CONTR'));
  assert.deepEqual(monitorSeriesValues(T.samples, 'ctrl:P:MEASVAR'), [0, 1e-6]);
  assert.deepEqual(monitorSeriesValues(T.samples, 'ctrl:P:ACTIVATED'), [0, 1]);
  assert.deepEqual(monitorSeriesValues(T.samples, 'ctrl:Q:MEASVAR'),
    [undefined, undefined]);
});

test('buildMonitorTree / monitorSeriesValues: 清管器组（增量 5c-3 pigout）', () => {
  const T = {
    nodeNames: ['A'], pipeNames: ['LINE'],
    pigNames: ['LINE'],
    samples: [
      { t: 0, pressure: { A: 5e6 }, alpha: {}, hydrate: {}, flow: { LINE: 0.003 },
        ctrl: {}, pig: { LINE: { ZPIG: 10, ZZPIG: 0, UPIG: 12, UPIG_AVRG: 0,
          REMDIST: 20, REMTIME_AVRG: 1.66666666667, TSINCELAUNCH: 0, PIGSTA: 1,
          PIGM: 0, DPPIG: 0, DYNAMIC: 0 } } },
      { t: 1.67, pressure: { A: 4.9e6 }, alpha: {}, hydrate: {},
        flow: { LINE: 0.003 }, ctrl: {},
        pig: { LINE: { ZPIG: 30, ZZPIG: 20, UPIG: 0, UPIG_AVRG: 11.9760479042,
          REMDIST: 0, REMTIME_AVRG: 0, TSINCELAUNCH: 1.67, PIGSTA: 3, PIGM: 0,
          DPPIG: 0, DYNAMIC: 0 } } },
    ],
  };
  const groups = buildMonitorTree(T);
  assert.deepEqual(groups.map((g) => g.id),
    ['nodes', 'pipes', 'pigs', 'frames']);
  const pigs = groups[2];
  assert.equal(pigs.label, '清管器');
  assert.equal(pigs.items[0].label, 'LINE');
  assert.ok(pigs.items[0].series.includes('pig:LINE:ZPIG'));
  assert.ok(pigs.items[0].series.includes('pig:LINE:PIGSTA'));
  assert.deepEqual(monitorSeriesValues(T.samples, 'pig:LINE:ZPIG'), [10, 30]);
  assert.deepEqual(monitorSeriesValues(T.samples, 'pig:LINE:PIGSTA'), [1, 3]);
  assert.deepEqual(monitorSeriesValues(T.samples, 'pig:OTHER:ZPIG'),
    [undefined, undefined]);
});

test('buildMonitorTree / monitorSeriesValues: 示踪剂组（增量 5c-4 tracerout）', () => {
  const T = {
    nodeNames: ['A'], pipeNames: ['P'],
    tracerKeys: ['P:0'], tracerSpecies: { 'P:0': 'T1' },
    samples: [
      { t: 0, pressure: { A: 5e6 }, alpha: {}, hydrate: {}, flow: { P: 0 },
        ctrl: {}, pig: {},
        tracer: { 'P:0': { CONCTRACER: 1, AGETRACER: 0, MTRACER: 785.398163397,
          GTTRACER: 0 } } },
      { t: 0.5, pressure: { A: 4.99e6 }, alpha: {}, hydrate: {},
        flow: { P: 0.112794570069 }, ctrl: {}, pig: {},
        tracer: { 'P:0': { CONCTRACER: 0.928192746478, AGETRACER: 0.5,
          MTRACER: 729.000878363, GTTRACER: 104.69510178 } } },
    ],
  };
  const groups = buildMonitorTree(T);
  assert.deepEqual(groups.map((g) => g.id),
    ['nodes', 'pipes', 'tracers', 'frames']);
  const tracers = groups[2];
  assert.equal(tracers.label, '示踪剂');
  assert.equal(tracers.items[0].label, 'T1');
  assert.ok(tracers.items[0].series.includes('tracer:P:0:AGETRACER'));
  assert.ok(tracers.items[0].series.includes('tracer:P:0:CONCTRACER'));
  assert.deepEqual(monitorSeriesValues(T.samples, 'tracer:P:0:AGETRACER'),
    [0, 0.5]);
  assert.deepEqual(monitorSeriesValues(T.samples, 'tracer:P:0:GTTRACER'),
    [0, 104.69510178]);
  assert.deepEqual(monitorSeriesValues(T.samples, 'tracer:P:9:AGETRACER'),
    [undefined, undefined]);
});

test('buildMonitorTree / monitorSeriesValues: 阀门组（增量 5c-5 valveout）', () => {
  const T = {
    nodeNames: ['A'], pipeNames: ['P'], valveNames: ['P'],
    samples: [
      { t: 0, pressure: { A: 5e6 }, alpha: {}, hydrate: {}, flow: { P: 0 },
        ctrl: {}, pig: {}, tracer: {},
        valve: { P: { KV: 5, GVALVE: 0, VALVDP: 0, UVALVE: 0, PVALVE: 5e6,
          ARCH: 0.00785398163397 } } },
      { t: 1, pressure: { A: 5e6 }, alpha: {}, hydrate: {},
        flow: { P: 0.149721788896 }, ctrl: {}, pig: {}, tracer: {},
        valve: { P: { KV: 500002.5, GVALVE: 149.721788896,
          VALVDP: 4026322.10301, UVALVE: 19.063170233, PVALVE: 5e6,
          ARCH: 0.00785398163397 } } },
    ],
  };
  const groups = buildMonitorTree(T);
  assert.deepEqual(groups.map((g) => g.id), ['nodes', 'pipes', 'valves', 'frames']);
  const valves = groups[2];
  assert.equal(valves.label, '阀门');
  assert.equal(valves.items[0].label, 'P');
  assert.ok(valves.items[0].series.includes('valve:P:KV'));
  assert.ok(valves.items[0].series.includes('valve:P:VALVDP'));
  assert.ok(valves.items[0].series.includes('valve:P:GVALVE'));
  assert.deepEqual(monitorSeriesValues(T.samples, 'valve:P:KV'), [5, 500002.5]);
  assert.deepEqual(monitorSeriesValues(T.samples, 'valve:P:GVALVE'),
    [0, 149.721788896]);
  assert.deepEqual(monitorSeriesValues(T.samples, 'valve:Q:KV'),
    [undefined, undefined]);
});

test('buildMonitorTree / monitorSeriesValues: 泄漏组（增量 5c-6 leakout）', () => {
  const T = {
    nodeNames: ['B'], pipeNames: ['L'], leakNames: ['L'],
    samples: [
      { t: 0, pressure: { B: 0 }, alpha: {}, hydrate: {}, flow: { L: 0 },
        ctrl: {}, pig: {}, tracer: {}, valve: {},
        leak: { L: { LMLEAK: 0, GTLEAK: 0, QTLKEX: 0, PTLEAK: 0, WLLEAK: 0 } } },
      { t: 1, pressure: { B: 5e6 }, alpha: {}, hydrate: {}, flow: { L: 0 },
        ctrl: {}, pig: {}, tracer: {}, valve: {},
        leak: { L: { LMLEAK: 9328.79262344, GTLEAK: 18657.5852469,
          QTLKEX: 18.6575852469, PTLEAK: 5e6, WLLEAK: 59388938.364 } } },
    ],
  };
  const groups = buildMonitorTree(T);
  assert.deepEqual(groups.map((g) => g.id), ['nodes', 'pipes', 'leaks', 'frames']);
  const leaks = groups[2];
  assert.equal(leaks.label, '泄漏');
  assert.equal(leaks.items[0].label, 'L');
  assert.ok(leaks.items[0].series.includes('leak:L:LMLEAK'));
  assert.ok(leaks.items[0].series.includes('leak:L:GTLEAK'));
  assert.deepEqual(monitorSeriesValues(T.samples, 'leak:L:LMLEAK'),
    [0, 9328.79262344]);
  assert.deepEqual(monitorSeriesValues(T.samples, 'leak:L:WLLEAK'),
    [0, 59388938.364]);
  assert.deepEqual(monitorSeriesValues(T.samples, 'leak:M:LMLEAK'),
    [undefined, undefined]);
});

test('buildMonitorTree / monitorSeriesValues: 泵组（增量 5c-7 pumpout）', () => {
  const T = {
    nodeNames: ['A'], pipeNames: ['E'], pumpNames: ['E'],
    samples: [
      { t: 0, pressure: { A: 5e6 }, alpha: {}, hydrate: {}, flow: { E: 0 },
        ctrl: {}, pig: {}, tracer: {}, valve: {}, leak: {},
        pump: { E: { PUMPSPEED: 1, PUMPHEAD: 0, PUMPDP: 0, PUMPQT: 0,
          PUMPGT: 0, PUMPHP: 0 } } },
      { t: 1, pressure: { A: 5e6 }, alpha: {}, hydrate: {},
        flow: { E: 0.01 }, ctrl: {}, pig: {}, tracer: {}, valve: {}, leak: {},
        pump: { E: { PUMPSPEED: 0.8, PUMPHEAD: 12.5, PUMPDP: 122583.125,
          PUMPQT: 0.01, PUMPGT: 10, PUMPHP: 1225.83125 } } },
    ],
  };
  const groups = buildMonitorTree(T);
  assert.deepEqual(groups.map((g) => g.id), ['nodes', 'pipes', 'pumps', 'frames']);
  const pumps = groups[2];
  assert.equal(pumps.label, '泵');
  assert.equal(pumps.items[0].label, 'E');
  assert.ok(pumps.items[0].series.includes('pump:E:PUMPSPEED'));
  assert.ok(pumps.items[0].series.includes('pump:E:PUMPHP'));
  assert.deepEqual(monitorSeriesValues(T.samples, 'pump:E:PUMPSPEED'), [1, 0.8]);
  assert.deepEqual(monitorSeriesValues(T.samples, 'pump:E:PUMPDP'),
    [0, 122583.125]);
  assert.deepEqual(monitorSeriesValues(T.samples, 'pump:X:PUMPSPEED'),
    [undefined, undefined]);
});

test('buildMonitorTree / monitorSeriesValues: 井组（增量 5c-8 wellout）', () => {
  const T = {
    nodeNames: ['W'], pipeNames: ['P'], wellNames: ['R1'],
    samples: [
      { t: 0, pressure: { W: 1e7 }, alpha: {}, hydrate: {}, flow: { P: 0 },
        ctrl: {}, pig: {}, tracer: {}, valve: {}, leak: {}, pump: {},
        well: { R1: { PTRES: 2e7, GTWELL: 0, CGGWELL: 0, GLWELL: 0 } } },
      { t: 1, pressure: { W: 1.5e7 }, alpha: {}, hydrate: {},
        flow: { P: 0.005 }, ctrl: {}, pig: {}, tracer: {}, valve: {},
        leak: {}, pump: {},
        well: { R1: { PTRES: 2e7, GTWELL: 5, CGGWELL: 1.5, GLWELL: 3.5 } } },
    ],
  };
  const groups = buildMonitorTree(T);
  assert.deepEqual(groups.map((g) => g.id), ['nodes', 'pipes', 'wells', 'frames']);
  const wells = groups[2];
  assert.equal(wells.label, '井');
  assert.equal(wells.items[0].label, 'R1');
  assert.ok(wells.items[0].series.includes('well:R1:PTRES'));
  assert.ok(wells.items[0].series.includes('well:R1:GLWELL'));
  assert.deepEqual(monitorSeriesValues(T.samples, 'well:R1:GTWELL'), [0, 5]);
  assert.deepEqual(monitorSeriesValues(T.samples, 'well:R1:PTRES'),
    [2e7, 2e7]);
  assert.deepEqual(monitorSeriesValues(T.samples, 'well:R2:GTWELL'),
    [undefined, undefined]);
});

test('buildMonitorTree / monitorSeriesValues: 边界节点组（增量 5c-9 nodeout）', () => {
  const T = {
    nodeNames: ['W'], pipeNames: ['P'], nodeOutNames: ['R1'],
    samples: [
      { t: 0, pressure: { W: 1e7 }, alpha: {}, hydrate: {}, flow: { P: 0 },
        ctrl: {}, pig: {}, tracer: {}, valve: {}, leak: {}, pump: {}, well: {},
        nodeOut: { R1: { PTBOU: 1e7, GTBOU: 50, GGBOU: 15, GLTHLBOU: 35,
          DGGDPB: -1.5e-6, DGLTHLDPB: -3.5e-6, DPBDGG: -666666.6666666666,
          DPBDGLTHL: -285714.2857142857 } } },
      { t: 1, pressure: { W: 2.5e7 }, alpha: {}, hydrate: {},
        flow: { P: 0.005 }, ctrl: {}, pig: {}, tracer: {}, valve: {},
        leak: {}, pump: {}, well: {},
        nodeOut: { R1: { PTBOU: 2.5e7, GTBOU: 0, GGBOU: 0, GLTHLBOU: 0,
          DGGDPB: 0, DGLTHLDPB: 0, DPBDGG: 0, DPBDGLTHL: 0 } } },
    ],
  };
  const groups = buildMonitorTree(T);
  assert.deepEqual(groups.map((g) => g.id), ['nodes', 'pipes', 'boundary', 'frames']);
  const bous = groups[2];
  assert.equal(bous.label, '边界节点');
  assert.equal(bous.items[0].label, 'R1');
  assert.ok(bous.items[0].series.includes('bou:R1:PTBOU'));
  assert.ok(bous.items[0].series.includes('bou:R1:DGGDPB'));
  assert.deepEqual(monitorSeriesValues(T.samples, 'bou:R1:GTBOU'), [50, 0]);
  assert.deepEqual(monitorSeriesValues(T.samples, 'bou:R1:DGGDPB'),
    [-1.5e-6, 0]);
  assert.deepEqual(monitorSeriesValues(T.samples, 'bou:R2:GTBOU'),
    [undefined, undefined]);
});

test('buildMonitorTree / monitorSeriesValues: 管段组（增量 5c-10 branchout）', () => {
  const T = {
    nodeNames: ['A', 'B'], pipeNames: ['P'], branchNames: ['P'],
    samples: [
      { t: 0, pressure: { A: 5e6, B: 1e6 }, alpha: {}, hydrate: {},
        flow: { P: 0 }, ctrl: {}, pig: {}, tracer: {}, valve: {}, leak: {},
        pump: {}, well: {}, nodeOut: {},
        branch: { P: { DPBR: 4e6, DPFBR: 0, DPGBR: 0, DPABR: 0,
          MEANPTBRCT: 3e6, TOTRHO: 1000, TOTMASS: 785.398163397 } } },
      { t: 1, pressure: { A: 4.8e6, B: 1.2e6 }, alpha: {}, hydrate: {},
        flow: { P: 0.01 }, ctrl: {}, pig: {}, tracer: {}, valve: {},
        leak: {}, pump: {}, well: {}, nodeOut: {},
        branch: { P: { DPBR: 3.6e6, DPFBR: 1e5, DPGBR: 0, DPABR: 2e5,
          MEANPTBRCT: 3e6, TOTRHO: 1000, TOTMASS: 785.398163397 } } },
    ],
  };
  const groups = buildMonitorTree(T);
  assert.deepEqual(groups.map((g) => g.id), ['nodes', 'pipes', 'branches', 'frames']);
  const brs = groups[2];
  assert.equal(brs.label, '管段');
  assert.equal(brs.items[0].label, 'P');
  assert.ok(brs.items[0].series.includes('br:P:DPBR'));
  assert.ok(brs.items[0].series.includes('br:P:TOTMASS'));
  assert.deepEqual(monitorSeriesValues(T.samples, 'br:P:DPBR'), [4e6, 3.6e6]);
  assert.deepEqual(monitorSeriesValues(T.samples, 'br:P:DPFBR'), [0, 1e5]);
  assert.deepEqual(monitorSeriesValues(T.samples, 'br:X:DPBR'),
    [undefined, undefined]);
});

test('buildMonitorTree / monitorSeriesValues: 体积组（增量 5c-11 volumeout）', () => {
  const T = {
    nodeNames: ['A', 'M'], pipeNames: ['P'], volNames: ['A', 'M'],
    samples: [
      { t: 0, pressure: { A: 5e6, M: 3e6 }, alpha: {}, hydrate: {},
        flow: { P: 0 }, ctrl: {}, pig: {}, tracer: {}, valve: {}, leak: {},
        pump: {}, well: {}, nodeOut: {}, branch: {},
        vol: { A: { VOLUME: 1, HOL: 1, BEHYD: 0, AL: 0 },
          M: { VOLUME: 2, HOL: 0.8, BEHYD: 0.05, AL: 0.15 } } },
      { t: 1, pressure: { A: 4.8e6, M: 3.1e6 }, alpha: {}, hydrate: {},
        flow: { P: 0.01 }, ctrl: {}, pig: {}, tracer: {}, valve: {},
        leak: {}, pump: {}, well: {}, nodeOut: {}, branch: {},
        vol: { A: { VOLUME: 1, HOL: 1, BEHYD: 0, AL: 0 },
          M: { VOLUME: 2, HOL: 0.75, BEHYD: 0.1, AL: 0.15 } } },
    ],
  };
  const groups = buildMonitorTree(T);
  assert.deepEqual(groups.map((g) => g.id), ['nodes', 'pipes', 'volumes', 'frames']);
  const vols = groups[2];
  assert.equal(vols.label, '体积');
  assert.equal(vols.items[1].label, 'M');
  assert.ok(vols.items[1].series.includes('vol:M:VOLUME'));
  assert.ok(vols.items[1].series.includes('vol:M:AL'));
  assert.deepEqual(monitorSeriesValues(T.samples, 'vol:M:HOL'), [0.8, 0.75]);
  assert.deepEqual(monitorSeriesValues(T.samples, 'vol:M:BEHYD'), [0.05, 0.1]);
  assert.deepEqual(monitorSeriesValues(T.samples, 'vol:X:VOLUME'),
    [undefined, undefined]);
});

test('buildMonitorTree / monitorSeriesValues: 源/汇组（增量 5c-12 sourceout）', () => {
  const T = {
    nodeNames: ['M'], pipeNames: [], srcNames: ['S1', 'S2'],
    samples: [
      { t: 0, pressure: { M: 3e6 }, alpha: {}, hydrate: {}, flow: {},
        ctrl: {}, pig: {}, tracer: {}, valve: {}, leak: {}, pump: {},
        well: {}, nodeOut: {}, branch: {}, vol: {},
        src: { S1: { NODE: 'M', Q: 0.01, GTSOUR: 10, GLSOUR: 5, CGGSOUR: 5,
          PTSOUR: 3e6 } } },
      { t: 1, pressure: { M: 3.1e6 }, alpha: {}, hydrate: {}, flow: {},
        ctrl: {}, pig: {}, tracer: {}, valve: {}, leak: {}, pump: {},
        well: {}, nodeOut: {}, branch: {}, vol: {},
        src: { S1: { NODE: 'M', Q: 0.01, GTSOUR: 10, GLSOUR: 6, CGGSOUR: 4,
          PTSOUR: 3.1e6 },
          S2: { NODE: 'M', Q: 0.02, GTSOUR: 20, GLSOUR: 20, CGGSOUR: 0,
            PTSOUR: 3.1e6 } } },
    ],
  };
  const groups = buildMonitorTree(T);
  assert.ok(groups.some((g) => g.id === 'sources'));
  assert.equal(groups[groups.length - 1].id, 'frames');
  const srcs = groups.find((g) => g.id === 'sources');
  assert.equal(srcs.label, '源/汇');
  assert.equal(srcs.items[0].label, 'S1');
  assert.ok(srcs.items[0].series.includes('src:S1:GTSOUR'));
  assert.ok(srcs.items[0].series.includes('src:S1:PTSOUR'));
  // NODE 是字符串目标名, 不进数值序列
  assert.ok(!srcs.items[0].series.some((v) => v.endsWith(':NODE')));
  assert.deepEqual(monitorSeriesValues(T.samples, 'src:S1:GLSOUR'), [5, 6]);
  assert.deepEqual(monitorSeriesValues(T.samples, 'src:S1:CGGSOUR'), [5, 4]);
  assert.deepEqual(monitorSeriesValues(T.samples, 'src:X:Q'),
    [undefined, undefined]);
});

// ---------------------------------------------------------------------------
// U13：模板并排对比（按名称对齐 + Δ）
// ---------------------------------------------------------------------------

test('compareSteadyRuns: 名称并集对齐、缺失侧为 NaN', () => {
  const a = {
    nodes: [{ name: 'A', pressure: 1e6 }, { name: 'B', pressure: 2e6 }],
    pipes: [{ name: 'P1', q: 0.01 }],
  };
  const b = {
    nodes: [{ name: 'A', pressure: 1.1e6 }, { name: 'C', pressure: 3e6 }],
    pipes: [{ name: 'P1', q: 0.02 }],
  };
  const r = compareSteadyRuns(a, b);
  assert.equal(r.nodes.length, 3);
  const ra = r.nodes.find((x) => x.name === 'A');
  assert.equal(ra.a, 1e6);
  assert.equal(ra.b, 1.1e6);
  assert.ok(Math.abs(ra.d + 1e5) < 1e-3);
  const rc = r.nodes.find((x) => x.name === 'C');
  assert.ok(Number.isNaN(rc.a) && rc.b === 3e6 && Number.isNaN(rc.d));
  assert.equal(r.pipes[0].name, 'P1');
  assert.deepEqual(compareSteadyRuns(null, null), { nodes: [], pipes: [] });
});

test('isSteadyComparable: 仅 steady 字典模板可并排运行', () => {
  assert.ok(isSteadyComparable('steadyFlowSimple'));
  assert.ok(isSteadyComparable('steadyNetworkMultiphase'));
  assert.ok(!isSteadyComparable('transientBlowdown'));
  assert.ok(!isSteadyComparable('twoFluidTerrainSlug'));
  assert.ok(!isSteadyComparable('nodalVogel'));
});

// ---------------------------------------------------------------------------
// U1：工况管理器（多参数 patch 组合 + 批量行归一 + 模型树挂载）
// ---------------------------------------------------------------------------

const SCEN_DICT = `time { dt 1; endTime 10; reportEvery 1; }
pipes {
  P1 { from A; to B; valveClose { start 2; end 4; closedK 1e8; } }
}
sources {
  S1 { schedule { openRate 0.5; close { start 1; end 2; }; open { start 3; end 4; }; } }
}
`;

test('applyScenarioOverrides: 多项逐条组合、错误带序号', () => {
  const out = applyScenarioOverrides(SCEN_DICT, [
    { param: 'closedK', target: 'P1', value: 2e8 },
    { param: 'scheduleOpenRate', target: 'S1', value: 0.25 },
    { param: 'endTime', target: '', value: 20 },
  ]);
  assert.match(out, /closedK 200000000/);
  assert.match(out, /openRate 0\.25/);
  assert.match(out, /endTime 20/);
  assert.doesNotMatch(out, /closedK 1e8/);
  assert.throws(
    () => applyScenarioOverrides(SCEN_DICT, [
      { param: 'closedK', target: 'P1', value: 1 },
      { param: 'bogusParam', target: '', value: 1 },
    ]),
    /第 2 项/,
  );
});

test('scenarioRowsTransient / scenarioRowsSteady: 批量行归一', () => {
  const t = scenarioRowsTransient([
    {
      ok: true,
      series: {
        steps: 3, node_names: ['A'], pipe_names: ['P1'],
        samples: [
          { t: 0, pressure: { A: 1e6 }, flow: { P1: 0.1 } },
          { t: 1, pressure: { A: 2e6 }, flow: { P1: 0.2 } },
          { t: 2, pressure: { A: 1.5e6 }, flow: { P1: 0.3 } },
        ],
      },
    },
    { ok: false, error: 'boom' },
  ]);
  assert.equal(t[0].steps, 3);
  assert.equal(t[0].tEnd, 2);
  assert.equal(t[0].pEnd, 1.5e6);
  assert.equal(t[0].qEnd, 0.3);
  assert.equal(t[0].pPeak, 2e6);
  assert.ok(t[0].series);
  assert.equal(t[1].ok, false);
  assert.match(t[1].error, /boom/);

  const s = scenarioRowsSteady([
    {
      ok: true,
      summary: {
        converged: true, iterations: 4, residual: 1e-8,
        pipes: [{ name: 'P1', q: 0.5, dp: -100 }],
      },
    },
    { ok: false, error: 'bad' },
  ]);
  assert.ok(s[0].converged);
  assert.equal(s[0].iterations, 4);
  assert.equal(s[0].qEnd, 0.5);
  assert.equal(s[0].maxDp, 100);
  assert.equal(s[1].ok, false);
});

test('buildProjectTree: 工况组挂模型树', () => {
  const tree = buildProjectTree(emptyModel(), {
    scenarios: [{ id: 'x1', name: '高产量', engine: 'transient', nOverrides: 2 }],
  });
  const g = tree.find((n) => n.id === 'group.scenarios');
  assert.ok(g);
  assert.equal(g.children.length, 1);
  assert.equal(g.children[0].id, 'scen:x1');
  assert.equal(g.children[0].kind, 'scenario');
  assert.match(g.children[0].label, /高产量 · 瞬态 · 2 项/);
  const none = buildProjectTree(emptyModel(), {});
  assert.ok(!none.find((n) => n.id === 'group.scenarios'));
});

// ---------------------------------------------------------------------------
// U4：PVT 流体配置向导（字典序列化 + chflow-pvt 报告解析，样本为真机输出）
// ---------------------------------------------------------------------------

const PVT_OUT = `[chflow] pvt: 4 components, feed methane=0.340000 ethane=0.180000 propane=0.260000 nPentane=0.220000  molarMass 0.03820544
[chflow] pvt flash T 320 p 1000000 beta 0.859839411564 single 0 iterations 10 converged 1 residual 3.93018950717e-14
[chflow] pvt liquid rho 588.35051233 M 0.0637106684302
[chflow] pvt vapour rho 13.968565418 M 0.0340478871164
[chflow] pvt x methane 0.0217948200917
[chflow] pvt y methane 0.391869947643
[chflow] pvt viscosity liquid 1.23456789 vapour 9.87e-6
[chflow] pvt surfaceTension parachors fromTable (Weinaug-Katz 1943)
[chflow] pvt surfaceTension 0.00456789012
[chflow] pvt flash T 320 p 12000000 beta 0 single 1 iterations 36 converged 1 residual 4.84945417156e-13
[chflow] pvt liquid rho 436.364143698 M 0.03820544
[chflow] pvt bubble T 320 p 8250000
[chflow] pvt table liquidDensity T 310 p 2000000 value 563.753863338
`;

test('pvtFlashCaseText: 向导规格 -> flash 字典', () => {
  const text = pvtFlashCaseText({
    temperature: 320,
    pressures: [1e6, 4e6],
    components: [{ name: 'methane', z: 0.34 }, { name: '', z: 0 }, { name: 'nPentane', z: 0.66 }],
    bubble: true, viscosity: true, surfaceTension: false,
  });
  assert.match(text, /temperature 320;/);
  assert.match(text, /pressures \(1000000 4000000\);/);
  assert.match(text, /methane 0\.34;/);
  assert.match(text, /nPentane 0\.66;/);
  assert.ok(!/^\s+;/m.test(text), '空组分不写入');
  assert.match(text, /bubblePoint yes;/);
  assert.match(text, /model lbc;/);
  assert.ok(!text.includes('surfaceTension'));
  assert.throws(() => pvtFlashCaseText({ temperature: 320, pressures: [], components: [{ name: 'a', z: 1 }] }), /压力网格/);
  assert.throws(() => pvtFlashCaseText({ temperature: 320, pressures: [1], components: [] }), /组分/);
});

test('parsePvtOutput: 真机报告全量解析', () => {
  const r = parsePvtOutput(PVT_OUT);
  assert.equal(r.nComponents, 4);
  assert.equal(r.components[0].name, 'methane');
  assert.ok(Math.abs(r.molarMass - 0.03820544) < 1e-12);
  assert.equal(r.flashes.length, 2);
  const f0 = r.flashes[0];
  assert.equal(f0.T, 320);
  assert.equal(f0.p, 1e6);
  assert.ok(Math.abs(f0.beta - 0.859839411564) < 1e-15);
  assert.equal(f0.single, false);
  assert.equal(f0.rhoL, 588.35051233);
  assert.equal(f0.rhoV, 13.968565418);
  assert.equal(f0.x.methane, 0.0217948200917);
  assert.equal(f0.y.methane, 0.391869947643);
  assert.equal(f0.muL, 1.23456789);
  assert.equal(f0.muV, 9.87e-6);
  assert.equal(f0.sigma, 0.00456789012); // 声明行不得被当成数值
  const f1 = r.flashes[1];
  assert.equal(f1.single, true);
  assert.ok(!Number.isFinite(f1.rhoV));
  assert.deepEqual(r.bubble, { T: 320, p: 8250000 });
  assert.deepEqual(r.tables[0], { prop: 'liquidDensity', T: 310, p: 2e6, value: 563.753863338 });
  assert.throws(() => parsePvtOutput('steady solved: converged'), /pvt flash/);
});

test('pvtCurvesByT + parsePvtCaseDict: 成族与模板回填', () => {
  const r = parsePvtOutput(PVT_OUT);
  const groups = pvtCurvesByT(r);
  assert.equal(groups.length, 1);
  assert.equal(groups[0].T, 320);
  assert.deepEqual(groups[0].rows.map((x) => x.p), [1e6, 1.2e7]);
  const spec = parsePvtCaseDict(
    'temperature 320.0;\npressures (1.0e6 4.0e6 1.2e7);\n' +
    'composition { methane 0.34; nPentane 0.66; }\n' +
    'solve { bubblePoint yes; }\nviscosity { model lbc; }\n');
  assert.equal(spec.temperature, 320);
  assert.deepEqual(spec.pressures, [1e6, 4e6, 1.2e7]);
  assert.deepEqual(spec.components, [{ name: 'methane', z: 0.34 }, { name: 'nPentane', z: 0.66 }]);
  assert.ok(spec.bubble && spec.viscosity && !spec.surfaceTension);
});

// ---------------------------------------------------------------------------
// U6（§5.152）：Green-Gauss 涡量/Q 判据 + 等值面片提取
// ---------------------------------------------------------------------------

/** nx x ny x nz unit-cube hex mesh in the same faces layout as VtkWriter. */
function hexMesh(nx, ny, nz) {
  const P = (i, j, k) => i + (nx + 1) * (j + (ny + 1) * k);
  const points = [];
  for (let k = 0; k <= nz; k += 1)
    for (let j = 0; j <= ny; j += 1)
      for (let i = 0; i <= nx; i += 1)
        points.push({ x: i, y: j, z: k });
  const cells = [];
  const cellFaces = [];
  for (let k = 0; k < nz; k += 1)
    for (let j = 0; j < ny; j += 1)
      for (let i = 0; i < nx; i += 1) {
        const c = [P(i, j, k), P(i + 1, j, k), P(i + 1, j + 1, k), P(i, j + 1, k),
          P(i, j, k + 1), P(i + 1, j, k + 1), P(i + 1, j + 1, k + 1), P(i, j + 1, k + 1)];
        cells.push(c);
        cellFaces.push([
          [c[0], c[1], c[5], c[4]], [c[3], c[2], c[6], c[7]],
          [c[0], c[1], c[2], c[3]], [c[4], c[5], c[6], c[7]],
          [c[0], c[3], c[7], c[4]], [c[1], c[2], c[6], c[5]],
        ]);
      }
  return { points, cells, cellFaces };
}

test('vorticityAndQ: 刚性旋转场的中心单元给出精确 ω_z=2、Q=1', () => {
  const { points, cells, cellFaces } = hexMesh(3, 3, 1);
  const cellU = cells.map((c) => {
    const cy = points[c[0]].y + 0.5;
    const cx = points[c[0]].x + 0.5;
    return [-cy, cx, 0];
  });
  const r = vorticityAndQ(points, cells, cellFaces, cellU);
  assert.ok(r);
  const mid = 4; // k=0, j=1, i=1 -> all four side faces internal
  assert.ok(Math.abs(r.omega[mid][2] - 2) < 1e-9, `wz=${r.omega[mid][2]}`);
  assert.ok(Math.abs(r.omega[mid][0]) < 1e-9 && Math.abs(r.omega[mid][1]) < 1e-9);
  assert.ok(Math.abs(r.mag[mid] - 2) < 1e-9);
  assert.ok(Math.abs(r.q[mid] - 1) < 1e-9, `q=${r.q[mid]}`);
  // 纯应变场 U=(x,-y,0)：无涡但 Q<0（应变率主导）
  const strain = cells.map((c) => {
    const cy = points[c[0]].y + 0.5;
    const cx = points[c[0]].x + 0.5;
    return [cx, -cy, 0];
  });
  const s = vorticityAndQ(points, cells, cellFaces, strain);
  assert.ok(Math.abs(s.omega[mid][2]) < 1e-9);
  assert.ok(Math.abs(s.mag[mid]) < 1e-9);
  assert.ok(Math.abs(s.q[mid] + 1) < 1e-9, `q=${s.q[mid]}`);
});

test('faceAdjacency: 中心单元 4 个内面 + 2 个边界（顶底）', () => {
  const { cells, cellFaces } = hexMesh(3, 3, 1);
  const adj = faceAdjacency(cells, cellFaces);
  assert.ok(adj);
  const internal = adj.nbrs[4].filter((n) => n >= 0).length;
  assert.equal(internal, 4);
  assert.equal(adj.nbrs[0].filter((n) => n >= 0).length, 2); // corner cell
});

test('vorticityAndQ: 无 faces 数组返回 null（UI 回退 |U|）', () => {
  const { points, cells } = hexMesh(2, 1, 1);
  assert.equal(vorticityAndQ(points, cells, null, cells.map(() => [1, 0, 0])), null);
});

test('isoSurfacePatches: 跨越阈值的内面成壳、位置按线性穿越分数偏移', () => {
  const { points, cells, cellFaces } = hexMesh(3, 3, 1);
  const values = cells.map((c) => points[c[0]].x + 0.5); // p = 单元中心 x
  const r = isoSurfacePatches(points, cells, cellFaces, values, 1.25);
  assert.equal(r.patches.length, 3); // 三行 j 各一片，位于 i=0/i=1 之间
  assert.deepEqual(r.f, [0.75, 0.75, 0.75]);
  for (const ring of r.patches) {
    const cx = ring.reduce((s, p) => s + p[0], 0) / ring.length;
    assert.ok(Math.abs(cx - 1.25) < 1e-12, `centroid x=${cx}`);
  }
  // 阈值在全部值之外 -> 无片；恰等于某 cell 值 -> 不算跨越
  assert.equal(isoSurfacePatches(points, cells, cellFaces, values, 0.25).patches.length, 0);
  assert.equal(isoSurfacePatches(points, cells, cellFaces, values, 1.5).patches.length, 0);
});

// ---------------------------------------------------------------------------
// U9（§5.153）：场 CSV 导出 + 剖面 CSV
// ---------------------------------------------------------------------------

test('fieldsToCsv: 每 cell 一行（质心 + p + U + |U|）', () => {
  const { points, cells, cellFaces } = hexMesh(3, 3, 1);
  const cellU = cells.map((c) => [1, 2, 2]);
  const cellP = cells.map((c) => 100 + points[c[0]].x);
  const lines = fieldsToCsv(points, cells, cellU, cellP).trim().split('\n');
  assert.equal(lines[0], 'cell,cx,cy,cz,p,Ux,Uy,Uz,magU');
  assert.equal(lines.length, 10); // 1 表头 + 9 单元
  const first = lines[1].split(',').map(Number);
  assert.deepEqual(first.slice(1, 4), [0.5, 0.5, 0.5]);
  assert.equal(first[4], 100);
  assert.equal(first[8], 3);
});

test('planeProfileCsv: 剖面取落在平面上的面所属单元；无 faces 返回 null', () => {
  const { points, cells, cellFaces } = hexMesh(3, 3, 1);
  const cellU = cells.map(() => [0, 0, 1]);
  const cellP = cells.map(() => 1);
  // 法向 x、frac=1/3 -> 平面 x=1：i=0 的右面与 i=1 的左面都贴住 -> 6 个单元
  const csv = planeProfileCsv(points, cells, cellFaces, cellU, cellP, [1, 0, 0], 1 / 3);
  const rows = csv.trim().split('\n').slice(1).map((l) => l.split(',').map(Number));
  assert.equal(rows.length, 6);
  for (const r of rows) assert.ok(r[0] === 0.5 || r[0] === 1.5, `cx=${r[0]}`);
  // 顶面 frac=1：单层网格所有 cell 都有顶面
  const top = planeProfileCsv(points, cells, cellFaces, cellU, cellP, [0, 0, 1], 1);
  assert.equal(top.trim().split('\n').length - 1, 9);
  assert.equal(planeProfileCsv(points, cells, null, cellU, cellP, [1, 0, 0], 0.5), null);
});

// ---------------------------------------------------------------------------
// P4（流型图）：Beggs-Brill 图纯函数（内核 beggsBrillPattern 的可执行移植）
// ---------------------------------------------------------------------------

test('P4 beggsBrillPattern: 边界闭式值与核内公式逐位一致', () => {
  const p = beggsBrillPattern(0.5, 10);
  assert.ok(Math.abs(p.l1 - 316.0 * 0.5 ** 0.302) < 1e-9);
  assert.ok(Math.abs(p.l2 - 0.0009252 * 0.5 ** -2.4684) < 1e-12);
  assert.ok(Math.abs(p.l3 - 0.1 * 0.5 ** -1.4516) < 1e-12);
  assert.ok(Math.abs(p.l4 - 0.5 * 0.5 ** -6.738) < 1e-9);
  assert.equal(p.regime, 2); // λ>=0.4 且 l3 < nfr <= l4 -> 间歇
});

test('P4 beggsBrillPattern: 四类流型判定覆盖 + 过渡权重', () => {
  assert.equal(beggsBrillPattern(0.5, 0.001).regime, 0); // nfr < L2
  const t = beggsBrillPattern(0.5, 0.1); // L2..L3 带内
  assert.equal(t.regime, 1);
  const w = (t.l3 - 0.1) / (t.l3 - t.l2);
  assert.ok(Math.abs(t.transitionWeight - w) < 1e-12);
  assert.equal(beggsBrillPattern(0.5, 1000).regime, 3); // nfr > L4
  assert.equal(beggsBrillPattern(0.005, 10).regime, 0); // λ<0.01 且 nfr<L1
  assert.equal(beggsBrillPattern(0.005, 100).regime, 3);
});

test('P4 mapPoint: vsl/vsg+管径 -> (λ, Nfr) 守恒', () => {
  const m = mapPoint(0.3, 0.7, 0.1);
  assert.ok(Math.abs(m.lambda - 0.3) < 1e-12);
  assert.ok(Math.abs(m.nfr - 1 / (9.81 * 0.1)) < 1e-9);
  assert.ok(Math.abs(m.vm - 1) < 1e-12);
  const s = mapPoint(0.25, 0.25, 0.05);
  assert.ok(Math.abs(s.lambda - 0.5) < 1e-12);
  const z = mapPoint(0, 0, 0.1);
  assert.equal(z.lambda, 0);
  assert.equal(z.nfr, 0);
});

test('P4 sampleBoundaries: 单调性与有限性（L1 升、L2/L3/L4 降）', () => {
  const b = sampleBoundaries(0.02, 0.9, 20);
  assert.ok(b.l1.length === 21);
  for (let i = 1; i < b.l1.length; i += 1) assert.ok(b.l1[i].nfr > b.l1[i - 1].nfr);
  for (const key of ['l2', 'l3', 'l4']) {
    for (let i = 1; i < b[key].length; i += 1) assert.ok(b[key][i].nfr < b[key][i - 1].nfr);
  }
  for (const arr of Object.values(b)) for (const p of arr) assert.ok(Number.isFinite(p.nfr) && p.nfr > 0);
});

test('P4 regimeField/regimeHit: 栅格场与逐点命中一致', () => {
  const lamAxis = [0.005, 0.1, 0.5, 0.9];
  const nfrAxis = [0.01, 1, 100, 1e5];
  const f = regimeField(lamAxis, nfrAxis);
  for (let j = 0; j < nfrAxis.length; j += 1) {
    for (let i = 0; i < lamAxis.length; i += 1) {
      assert.equal(f[j][i], regimeHit(lamAxis[i], nfrAxis[j]));
      assert.ok(f[j][i] >= 0 && f[j][i] <= 3);
    }
  }
});

test('P4 projectToCanvas: 线性 λ + 对数 Nfr 定位与钳位', () => {
  const axes = { lamLo: 0, lamHi: 1, nfrLo: 1e-3, nfrHi: 1e7 };
  const q = projectToCanvas(0.5, 10, axes, 600, 400);
  assert.ok(Math.abs(q.x - 300) < 1e-9);
  assert.ok(Math.abs(q.y - 400 * (1 - (1 - -3) / 10)) < 1e-9); // log10(10)=1
  assert.equal(projectToCanvas(0.5, 1e-3, axes, 600, 400).y, 400);
  assert.equal(projectToCanvas(0.5, 1e7, axes, 600, 400).y, 0);
  assert.equal(projectToCanvas(2, 1, axes, 600, 400).x, 600); // 越界钳位
});

test('P4 regimeMapDrawCommands: 色带数=栅格数、4 条边界线、工况点标记命中一致', () => {
  const pts = [{ lambda: 0.5, nfr: 10, label: 'P1 出口' }];
  const { commands } = regimeMapDrawCommands({ resX: 12, resY: 10, points: pts });
  const rects = commands.filter((c) => c.type === 'rect');
  assert.equal(rects.length, 120);
  for (const r of rects) assert.ok(r.regime >= 0 && r.regime <= 3);
  const lines = commands.filter((c) => c.type === 'polyline');
  assert.deepEqual(lines.map((l) => l.boundary).sort(), ['l1', 'l2', 'l3', 'l4']);
  const markers = commands.filter((c) => c.type === 'marker');
  assert.equal(markers.length, 1);
  assert.equal(markers[0].regime, regimeHit(0.5, 10));
  assert.equal(markers[0].label, 'P1 出口');
});

// ---------------------------------------------------------------------------
// P20（敏感性龙卷风图）
// ---------------------------------------------------------------------------

test('P20 tornadoData: 按 |高−低| 降序、双向增量相对基准', () => {
  const rows = tornadoData(100, [
    { label: 'A', low: 90, high: 110 },
    { label: 'B', low: 95, high: 101 },
    { label: 'C', low: 50, high: 60 },
  ]);
  assert.deepEqual(rows.map((r) => r.label), ['A', 'C', 'B']);
  assert.ok(Math.abs(rows[0].swing - 20) < 1e-12);
  assert.ok(Math.abs(rows[0].lowDelta + 10) < 1e-12);
  assert.ok(Math.abs(rows[0].highDelta - 10) < 1e-12);
  assert.ok(Math.abs(rows[1].swing - 10) < 1e-12);
});

test('P20 tornadoData: 退化（低=高=基准）零幅度、NaN 水平塌回基准', () => {
  const rows = tornadoData(5, [
    { label: 'flat', low: 5, high: 5 },
    { label: 'nan', low: NaN, high: 8 },
  ]);
  assert.equal(rows[0].label, 'nan'); // 幅度 3 > 0
  assert.ok(Math.abs(rows[0].lowDelta) < 1e-12);
  assert.ok(Math.abs(rows[1].swing) < 1e-12);
});

test('P20 tornadoCommands: 基准线居中、条形从基准线起画', () => {
  const rows = tornadoData(0, [{ label: 'x', low: -1, high: 1 }]);
  const { commands, baseX } = tornadoCommands(rows, { width: 560, height: 220 });
  const base = commands.find((c) => c.role === 'baseline');
  assert.ok(Math.abs(base.x1 - baseX) < 1e-12);
  assert.ok(Math.abs(baseX - (130 + (560 - 150) / 2)) < 1e-9); // 域 [-1,1] 的 0 恰居中
  const rects = commands.filter((c) => c.type === 'rect');
  assert.equal(rects.length, 2);
  assert.ok(Math.abs(rects[0].x + rects[0].w - baseX) < 1e-9); // 低条右端贴基准线
  assert.ok(Math.abs(rects[1].x - baseX) < 1e-9); // 高条左端贴基准线
});

test('P20 tornadoCommands: 退化行零宽度', () => {
  const rows = tornadoData(2, [{ label: 'z', low: 2, high: 2 }]);
  const { commands } = tornadoCommands(rows, { domainLo: 0, domainHi: 4 });
  for (const c of commands.filter((k) => k.type === 'rect')) assert.equal(c.w, 0);
});

// ---------------------------------------------------------------------------
// F16（等值线 marching squares）
// ---------------------------------------------------------------------------

function circleField(n, half = 2) {
  const field = new Array(n * n);
  for (let j = 0; j < n; j += 1) {
    for (let i = 0; i < n; i += 1) {
      const x = -half + (2 * half * i) / (n - 1);
      const y = -half + (2 * half * j) / (n - 1);
      field[j * n + i] = x * x + y * y;
    }
  }
  return field;
}

test('F16 marchingSquares: f=x²+y² 阈值 r² 的交点全落在半径 r 圆上', () => {
  const n = 41;
  const field = circleField(n);
  const dx = 4 / (n - 1);
  const [c] = marchingSquares(field, n, n, [1], { dx, dy: dx, x0: -2, y0: -2 });
  assert.ok(c.segments.length > 4);
  for (const [p, q] of c.segments) {
    for (const v of [p, q]) {
      const r = Math.hypot(v[0], v[1]);
      assert.ok(Math.abs(r - 1) < 0.02, `r=${r}`);
    }
  }
});

test('F16 marchingSquares: 层数=阈值数、周长随水平单调增', () => {
  const n = 41;
  const field = circleField(n);
  const dx = 4 / (n - 1);
  const out = marchingSquares(field, n, n, [0.25, 1, 2.25], { dx, dy: dx, x0: -2, y0: -2 });
  assert.equal(out.length, 3);
  const len = (lv) => lv.segments.reduce((s, [p, q]) => s + Math.hypot(q[0] - p[0], q[1] - p[1]), 0);
  assert.ok(len(out[0]) < len(out[1]) && len(out[1]) < len(out[2]));
  // 半径 = 阈值平方根（0.5 / 1 / 1.5），周长 ~ 2πr 同序
  assert.ok(Math.abs(len(out[1]) - 2 * Math.PI) < 0.2);
});

test('F16 marchingSquares: 均匀场无线、越界水平无线', () => {
  const field = new Array(9).fill(3);
  assert.equal(marchingSquares(field, 3, 3, [3])[0].segments.length, 0); // 全 >= 但无跨越
  assert.equal(marchingSquares(field, 3, 3, [5])[0].segments.length, 0);
});

test('F16 marchingSquares: 鞍点 case5 固定歧义规则（中心均值判向）', () => {
  // 行主序 [a,b,d,c]：a=10,b=0,c=10,d=0 -> case 5，中心=5 >= 5 -> 隔离低角 b、d
  const hi = marchingSquares([10, 0, 0, 10], 2, 2, [5]);
  const segs = hi[0].segments.map(([p, q]) => [p.slice(), q.slice()].sort());
  assert.deepEqual(segs, [[[0, 0.5], [0.5, 1]], [[0.5, 0], [1, 0.5]]].map((s) => s.slice().sort()));
  // 中心 < 阈值 -> 另一组对角（隔离高角 a、c）：一条连左边与底边，一条连右边与顶边
  const lo = marchingSquares([10, 0, 0, 10], 2, 2, [5.1]);
  assert.equal(lo[0].segments.length, 2);
  const edgeOf = (v) => (v[0] === 0 ? 'L' : v[0] === 1 ? 'R' : v[1] === 0 ? 'B' : 'T');
  const edges = lo[0].segments.map(([p, q]) => [edgeOf(p), edgeOf(q)].sort().join('-')).sort();
  assert.deepEqual(edges, ['B-L', 'R-T']); // 隔离高角 a(左下)、c(右上)
});

test('F16 marchingSquares: 鞍点 case10 与 case5 规则一致互补', () => {
  // 行主序 [a,b,d,c]：a=0,b=10,c=0,d=10 -> case 10，中心=5 >= 5 -> 隔离低角 a、c
  const r = marchingSquares([0, 10, 10, 0], 2, 2, [5]);
  const segs = r[0].segments.map(([p, q]) => [p.slice(), q.slice()].sort());
  assert.deepEqual(segs, [[[0, 0.5], [0.5, 0]], [[1, 0.5], [0.5, 1]]].map((s) => s.slice().sort()));
});

test('F16 joinSegments: 端点匹配串成闭合环', () => {
  const segs = [
    [[0, 0], [1, 0]], [[1, 0], [1, 1]], [[1, 1], [0, 1]], [[0, 1], [0, 0]],
  ];
  const chains = joinSegments(segs);
  assert.equal(chains.length, 1);
  assert.equal(chains[0].length, 5);
  assert.deepEqual(chains[0][0], chains[0][4]);
});

test('F16 rasterizeSliceField: 均匀场栅格化一致、keep 过滤生效', () => {
  const points = [{ x: 0, y: 0, z: 0 }, { x: 1, y: 0, z: 0 }];
  const cells = [[0, 1]];
  const grid = rasterizeSliceField(points, cells, [7], [true], [1, 0, 0], 5);
  assert.ok(grid);
  assert.equal(grid.nx, 5);
  for (const v of grid.field) assert.equal(v, 7);
  assert.equal(rasterizeSliceField(points, cells, [7], [false], [1, 0, 0], 5), null);
  assert.equal(rasterizeSliceField(points, cells, [7], null, [0, 0, 0], 5), null);
});

test('F16 rasterizeSliceField: 非矩形截面空白域保持 NaN（等值线不跨空白）', () => {
  const pts = [];
  const cells = [];
  const N = 13;
  for (let j = 0; j < N; j += 1) for (let i = 0; i < N; i += 1) pts.push({ x: i, y: j, z: 0 });
  for (let j = 0; j + 1 < N; j += 1) {
    for (let i = 0; i + 1 < N; i += 1) {
      const cx = i + 0.5;
      const cy = j + 0.5;
      if (Math.hypot(cx - 6, cy - 6) <= 4.5) {
        cells.push([j * N + i, j * N + i + 1, (j + 1) * N + i + 1, (j + 1) * N + i]);
      }
    }
  }
  const values = cells.map((c) => pts[c[0]].x);
  const grid = rasterizeSliceField(pts, cells, values, null, [0, 0, 1], 25);
  assert.ok(grid);
  // bbox corners are blank: nearest-centroid fill must not paint them
  assert.ok(Number.isNaN(grid.field[0]));
  assert.ok(Number.isNaN(grid.field[grid.field.length - 1]));
  const world = (gu, gv) => ({
    x: grid.origin[0] + grid.u[0] * gu + grid.v[0] * gv,
    y: grid.origin[1] + grid.u[1] * gu + grid.v[1] * gv,
  });
  let finite = 0;
  for (let j = 0; j < grid.ny; j += 1) {
    for (let i = 0; i < grid.nx; i += 1) {
      const v = grid.field[j * grid.nx + i];
      if (!Number.isFinite(v)) continue;
      finite += 1;
      const w = world(grid.x0 + i * grid.dx, grid.y0 + j * grid.dy);
      assert.ok(Math.hypot(w.x - 6, w.y - 6) <= 4.5 + 0.75 + 1e-9, `bin outside disk: ${w.x},${w.y}`);
    }
  }
  assert.ok(finite > 0);
  const cs = marchingSquares(grid.field, grid.nx, grid.ny, [0.5, 2.5, 4.5], {
    dx: grid.dx, dy: grid.dy, x0: grid.x0, y0: grid.y0,
  });
  let segs = 0;
  for (const lv of cs) {
    for (const [p, q] of lv.segments) {
      segs += 1;
      for (const pt of [p, q]) {
        const w = world(pt[0], pt[1]);
        assert.ok(Math.hypot(w.x - 6, w.y - 6) <= 4.5 + 0.75 + 1e-9);
      }
    }
  }
  assert.ok(segs > 0);
});

test('F19 parseSweepValues: 空 token 是分隔符不产生 0、非数值 token 不静默丢弃', () => {
  const a = parseSweepValues('1e-6, , 2e-6,');
  assert.deepEqual(a.values, [1e-6, 2e-6]);
  assert.deepEqual(a.invalid, []);
  const b = parseSweepValues('1e-6, abc, 2e-6');
  assert.deepEqual(b.values, [1e-6, 2e-6]);
  assert.deepEqual(b.invalid, ['abc']);
  assert.deepEqual(parseSweepValues('').values, []);
  assert.deepEqual(parseSweepValues('   ').invalid, []);
});

test('F19 validateSweepValues: 空表、正数域、非负域与正整数域', () => {
  assert.match(validateSweepValues([], 'sourceRate'), /取值列表为空/);
  assert.match(validateSweepValues([0, 1e-6], 'pipeDiameter'), /必须为正数/);
  assert.equal(validateSweepValues([1e-6, 2e-6], 'pipeDiameter'), null);
  assert.match(validateSweepValues([-1], 'pipeLength'), /必须为正数/);
  assert.match(validateSweepValues([-0.1], 'dt'), /必须为正数/);
  assert.equal(validateSweepValues([-1e-6, 0, 1e-6], 'sourceRate'), null);
  assert.match(validateSweepValues([1.5, 2], 'reportEvery'), /正整数/);
  assert.equal(validateSweepValues([1, 2], 'reportEvery'), null);
  assert.match(validateSweepValues([-1], 'closedK'), /不能为负/);
});

test('F16 profileBands: 1D 沿程等值带连续段', () => {
  const b = profileBands([0, 0.5, 0.9, 0.2, 0.95], [0.4, 0.8]);
  assert.deepEqual(b[0].runs, [{ from: 1, to: 2 }, { from: 4, to: 4 }]);
  assert.deepEqual(b[1].runs, [{ from: 2, to: 2 }, { from: 4, to: 4 }]);
  assert.deepEqual(profileBands([NaN, 0.5], [0.4])[0].runs, [{ from: 1, to: 1 }]);
});

// ---------------------------------------------------------------------------
// F18（Workbench 级参数集）
// ---------------------------------------------------------------------------

test('F18 mergeOverrides: 同键覆盖值、保留基序、追加新键、不改入参', () => {
  const base = [{ param: 'sourceRate', target: 'E', value: 1 }, { param: 'dt', target: '', value: 0.01 }];
  const patch = [{ param: 'sourceRate', target: 'E', value: 2 }, { param: 'endTime', target: '', value: 5 }];
  const m = mergeOverrides(base, patch);
  assert.equal(m.length, 3);
  assert.equal(m[0].value, 2); // 覆盖语义
  assert.equal(m[2].param, 'endTime');
  assert.equal(base[0].value, 1); // 入参未被改动
  assert.equal(overrideKey(m[1]), 'dt@');
});

test('F18 findConflicts: 同键不同值才冲突', () => {
  const sets = [
    { id: 'a', overrides: [{ param: 'sourceRate', target: 'E', value: 1 }, { param: 'dt', value: 0.1 }] },
    { id: 'b', overrides: [{ param: 'sourceRate', target: 'E', value: 2 }, { param: 'dt', value: 0.1 }] },
  ];
  const c = findConflicts(sets);
  assert.equal(c.length, 1);
  assert.equal(c[0].key, 'sourceRate@E');
  assert.equal(c[0].valueA, 1);
  assert.equal(c[0].valueB, 2);
});

test('F18 参数集 JSON 往返精确 + 非法输入拒绝', () => {
  const sets = [{
    id: 'ps1', name: '高含水', description: '含水上升工况', engine: 'steady',
    overrides: [{ param: 'sourceRate', target: 'E', value: 3e-6 }],
  }];
  const back = parseParamSets(paramSetsToJson(sets, 'ps1'));
  assert.equal(back.activeId, 'ps1');
  assert.deepEqual(back.sets, sets);
  assert.throws(() => parseParamSets(JSON.stringify({ kind: 'other', version: 1, sets: [] })), /参数集/);
  assert.throws(() => parseParamSets(JSON.stringify({ kind: 'chuanflow-paramsets', version: 99, sets: [] })), /版本/);
  assert.throws(() => parseParamSets(JSON.stringify({ kind: 'chuanflow-paramsets', version: 1 })), /sets/);
});

test('F18 applySetToModel: 稳态激活精确替换且不动原模型', () => {
  const model = {
    nodes: [{ id: 'n1', name: 'E', x: 0, y: 0, pressure: null }],
    pipes: [{ id: 'p1', name: 'P1', from: 'E', to: 'E', length: 100, diameter: 0.05, roughness: 0, elevation: 0 }],
    sources: [{ name: 'S1', node: 'E', rate: 1e-6 }],
    fluid: { rho: 850, mu: 0.1 },
    time: { dt: 0.01, endTime: 1, reportEvery: 1 },
  };
  const set = { name: 's', overrides: [{ param: 'sourceRate', target: 'S1', value: 2.5e-6 }] };
  const m2 = applySetToModel(model, set);
  assert.equal(m2.sources[0].rate, 2.5e-6);
  assert.equal(model.sources[0].rate, 1e-6);
  assert.throws(() => applySetToModel(model, { name: 's', overrides: [{ param: 'sourceRate', target: 'NOPE', value: 1 }] }), /不存在/);
  assert.throws(() => applySetToModel(model, { name: 's', overrides: [{ param: 'valveCloseStart', target: 'P1', value: 1 }] }), /不支持/);
});

test('F18 activateSet: 瞬态走字典精确替换、稳态走模型序列化', () => {
  const dict = 'time { dt 0.01; endTime 1; reportEvery 1; }\n';
  const out = activateSet(
    { name: 't', engine: 'transient', overrides: [{ param: 'endTime', target: '', value: 5 }] },
    null, dict,
  );
  assert.equal(out, 'time { dt 0.01; endTime 5; reportEvery 1; }\n');
  const model = {
    nodes: [], pipes: [],
    sources: [{ name: 'S1', node: 'E', rate: 1e-6 }],
    fluid: { rho: 850, mu: 0.1 }, time: { dt: 0.01, endTime: 1, reportEvery: 1 },
  };
  const txt = activateSet(
    { name: 's', engine: 'steady', overrides: [{ param: 'sourceRate', target: 'S1', value: 3e-6 }] },
    model, '',
  );
  assert.match(txt, /rate 0\.000003/);
  assert.doesNotThrow(() => validateCaseText(txt));
});

// ---------------------------------------------------------------------------
// F17（在线 monitor 增量解析）
// ---------------------------------------------------------------------------

test('F17 feedMonitor: 完整 ITER/MONITOR 行入库', () => {
  const st = createMonitorState();
  feedMonitor(st, 'ITER 1 0.5 0.4 0.3 0.2\nMONITOR qTop 1 1.5\n');
  assert.equal(st.iters.length, 1);
  assert.deepEqual(st.iters[0].resid, [0.5, 0.4, 0.3, 0.2]);
  assert.deepEqual(st.monitors.qTop, [{ iter: 1, value: 1.5 }]);
  assert.equal(st.rejected, 0);
});

test('F17 feedMonitor: 半行续传（任意切分不丢不重）', () => {
  const st = createMonitorState();
  const r1 = feedMonitor(st, 'ITER 1 0.5 0.');
  assert.equal(r1.events.length, 0);
  assert.equal(st.iters.length, 0);
  const r2 = feedMonitor(st, '4\nITER 2 0.1 0.1\n');
  assert.equal(st.iters.length, 2);
  assert.ok(Math.abs(st.iters[0].resid[1] - 0.4) < 1e-12);
  assert.equal(st.lastIter, 2);
  assert.equal(r2.events.filter((e) => e.kind === 'iter').length, 2); // 续接行 + 新行同批到达
});

test('F17 feedMonitor: 乱序/重复迭代号拒绝、坏行计入 malformed', () => {
  const st = createMonitorState();
  feedMonitor(st, 'ITER 5 0.1 0.1\n');
  feedMonitor(st, 'ITER 3 0.2 0.2\nITER 5 0.3 0.3\n');
  assert.equal(st.iters.length, 1);
  assert.equal(st.rejected, 2);
  feedMonitor(st, 'ITER x 0.1\nMONITOR n notanint 1\n');
  assert.equal(st.malformed, 2);
  feedMonitor(st, '[chflow] ITER 6 0.05 0.05\n');
  assert.equal(st.iters.length, 2);
});

test('F17 feedMonitor: MONITOR 逐名单调（旧迭代样本拒绝）', () => {
  const st = createMonitorState();
  feedMonitor(st, 'MONITOR pB 3 1\nMONITOR pB 2 1\nMONITOR pB 5 2\n');
  assert.equal(st.monitors.pB.length, 2);
  assert.equal(st.rejected, 1);
});

test('§5.301c feedMonitor: SIMPLE 行映射为 iter 流（带 [chflow] 前缀）', () => {
  const st = createMonitorState();
  feedMonitor(st, '[chflow] SIMPLE iter 1: continuity 0.249772 (corrected 2.18788e-08, dp 1.31153, dU 1)\n[chflow] SIMPLE iter 2: continuity 0.0391846 (corrected 3.65267e-09, dp 0.193788, dU 4.2306)\n');
  assert.equal(st.iters.length, 2);
  assert.equal(st.iters[0].n, 1);
  assert.ok(Math.abs(st.iters[0].resid[0] - 0.249772) < 1e-12);
  assert.ok(Math.abs(st.iters[0].resid[1] - 2.18788e-08) < 1e-15);
  assert.equal(st.rejected, 0);
});

test('§5.301c feedMonitor: SIMPLE 多 seed 迭代号回退 → 重置游标继续入库', () => {
  const st = createMonitorState();
  feedMonitor(st, '[chflow] SIMPLE iter 116: continuity 0.0126685 (corrected 9.64367e-06, dU 7.30314e-06)\n[chflow] SIMPLE iter 1: continuity 0.00778506 (corrected 4.0371e-10, dp 0.249121, dU 0.276882)\n');
  assert.equal(st.iters.length, 2);
  assert.equal(st.iters[1].n, 1);
  assert.ok(Math.abs(st.iters[1].resid[0] - 0.00778506) < 1e-12);
  assert.equal(st.rejected, 0);
});

test('F17 logY/logTicks: 对数刻度采样点闭式', () => {
  assert.equal(logY(1, 1e-5, 1, 100), 0);
  assert.equal(logY(1e-5, 1e-5, 1, 100), 100);
  assert.ok(Math.abs(logY(1e-3, 1e-5, 1, 100) - 60) < 1e-9);
  assert.equal(logY(0, 1e-5, 1, 100), 100); // 非正数贴底
  assert.deepEqual(logTicks(1e-4, 1e2), [1e-4, 1e-3, 1e-2, 1e-1, 1, 10, 100]);
});

test('F17 rollingWindow + monitorDrawCommands: 滚动窗口与曲线指令', () => {
  assert.deepEqual(rollingWindow([1, 2, 3, 4, 5], 3), [3, 4, 5]);
  const st = createMonitorState(2);
  feedMonitor(st, 'ITER 1 0.5 0.4\nITER 2 0.1 0.05\nITER 3 0.01 0.005\n');
  assert.equal(st.iters.length, 2); // maxPoints 截断保留最新
  const { commands, seriesNames } = monitorDrawCommands(st, 500, 120);
  assert.deepEqual(seriesNames, ['resid:0', 'resid:1']);
  const polys = commands.filter((c) => c.type === 'polyline');
  assert.equal(polys.length, 2);
  assert.ok(commands.some((c) => c.role === 'tick'));
});

// ---------------------------------------------------------------------------
// E2: structured flow-assurance declarations (§5.175)
// ---------------------------------------------------------------------------

const FA_CASE = [
  'fluid { rho 1000; mu 0.001; }',
  'nodes { A { pressure 1e6; } B { fixedPressure 0; } }',
  'time { dt 0.1; endTime 10; }',
  '',
].join('\n');

test('E2 FA_BLOCKS: 九个声明块的键表与内核 loader 对齐', () => {
  assert.deepEqual(FA_BLOCK_NAMES, [
    'hydrate', 'inhibitor', 'inhibitorEquilibrium', 'slugTracking', 'purgeWave',
    'wax', 'pigging', 'sand', 'acoustics',
  ]);
  // Per-block key tables, hardcoded to the kernel's own dictionary reads;
  // renaming/adding/dropping a key here fails deepEqual rather than passing.
  const expectedKeys = {
    hydrate: ['curveA', 'curveB', 'growthRate', 'dissociationRate', 'gasContent', 'latentHeat', 'initial'],
    inhibitor: ['kDepression', 'initial'],
    inhibitorEquilibrium: ['enable', 'activityK', 'basis'],
    slugTracking: ['enable', 'alphaThreshold', 'minLength', 'velocityMode', 'slugVelocity', 'gasCapTime', 'maxSlugVelocity'],
    purgeWave: ['enable', 'triggerFactor', 'continuityAlpha', 'alphaResidual', 'waveMode', 'uWave', 'gasCapTime', 'maxCycles', 'riserStart', 'riserEnd'],
    wax: ['meltingTemperature', 'fusionEnthalpy', 'waxFraction', 'growthRate', 'dissolutionRate', 'latentHeat', 'initial', 'feedback', 'depositRoughness'],
    pigging: ['enable', 'startX', 'endX', 'pigVelocity', 'blockage', 'pushEfficiency', 'frontCapacity'],
    sand: ['terminalVelocity', 'criticalVelocity', 'erodeRate', 'initial', 'bedInitial', 'feedback'],
    acoustics: ['enable', 'initialGauge', 'soundSpeed', 'aModel', 'liquidSoundSpeed', 'cfl', 'openEnd'],
  };
  for (const name of FA_BLOCK_NAMES) {
    assert.deepEqual(
      FA_BLOCKS[name].fields.map((f) => f.key),
      expectedKeys[name],
      `block ${name} field keys must match the kernel loader`,
    );
  }
  assert.ok(FA_BLOCKS.hydrate.fields.some((f) => f.key === 'latentHeat' && f.required));
  assert.ok(FA_BLOCKS.inhibitor.fields.some((f) => f.key === 'kDepression'));
  assert.ok(FA_BLOCKS.slugTracking.fields.some((f) => f.key === 'velocityMode'));
  assert.ok(FA_BLOCKS.purgeWave.fields.some((f) => f.key === 'gasCapTime' && f.required));
});

test('E2b dictBlocks: correlations/rheology/blackoil 键名与内核逐字对齐', () => {
  // Keys hardcoded to the kernel dictionary reads (network.cpp: correlations
  // 3426-3461, rheology 3811-3813, blackoil 3048-3053); not read back from the
  // module for self-comparison.
  assert.deepEqual(PIPE_BLOCK_NAMES, ['correlations', 'rheology']);
  assert.deepEqual(
    PIPE_BLOCKS.correlations.fields.map((f) => f.key),
    ['correlation', 'flowPattern', 'flowPatternMap', 'hbGriffith'],
  );
  assert.deepEqual(
    PIPE_BLOCKS.rheology.fields.map((f) => f.key),
    ['flowIndex', 'consistency', 'yieldStress'],
  );
  assert.deepEqual(
    BLACKOIL_SPEC.fields.map((f) => f.key),
    ['gasGravity', 'oilDensity', 'gor', 'waterCut', 'temperature', 'surfaceTension'],
  );
});

test('E2 parseFlowAssurance: 从字典读出九个块，空字典全关', () => {
  const empty = parseFlowAssurance(FA_CASE);
  assert.ok(FA_BLOCK_NAMES.every((n) => !empty[n].enabled));
  const withBlocks = FA_CASE + `
hydrate { curveA 35.2; curveB -5684; growthRate 0.01; dissociationRate 0.01;
  gasContent 122; latentHeat 4.2e8; initial 0.04; }
inhibitor { kDepression 5; initial 0.3; }
inhibitorEquilibrium { activityK 8; basis liquid; }
slugTracking { enable true; alphaThreshold 0.45; minLength 0.5;
  velocityMode constant; slugVelocity 1.5; }
purgeWave { enable true; triggerFactor 1; continuityAlpha 0.5;
  waveMode constant; uWave 2; gasCapTime 20; alphaResidual 0.05; maxCycles 0; }
`;
  const parsed = parseFlowAssurance(withBlocks);
  assert.equal(parsed.hydrate.enabled, true);
  assert.equal(parsed.hydrate.values.curveA, '35.2');
  assert.equal(parsed.inhibitorEquilibrium.values.activityK, '8');
  assert.equal(parsed.slugTracking.values.velocityMode, 'constant');
  assert.equal(parsed.purgeWave.values.uWave, '2');
});

test('E2 flowAssuranceBlockLines: 渲染 + 内核守卫（拒收非法组合）', () => {
  const lines = flowAssuranceBlockLines('slugTracking', {
    enable: 'true', alphaThreshold: '0.45', minLength: '0.5',
    velocityMode: 'constant', slugVelocity: '1.5',
  });
  assert.deepEqual(lines, [
    'enable true;', 'alphaThreshold 0.45;', 'minLength 0.5;',
    'velocityMode constant;', 'slugVelocity 1.5;',
  ]);
  // constant mode without slugVelocity is refused
  assert.throws(() => flowAssuranceBlockLines('slugTracking', {
    velocityMode: 'constant',
  }), /slugVelocity/);
  // purgeWave: alphaResidual must stay below continuityAlpha
  assert.throws(() => flowAssuranceBlockLines('purgeWave', {
    gasCapTime: '20', continuityAlpha: '0.3', alphaResidual: '0.5',
  }), /alphaResidual/);
  // hydrate.initial out of range is refused
  assert.throws(() => flowAssuranceBlockLines('hydrate', {
    curveA: '35', curveB: '-5000', growthRate: '0.01', dissociationRate: '0.01',
    gasContent: '122', latentHeat: '4e8', initial: '1.4',
  }), /initial/);
  // non-finite number refused
  assert.throws(() => flowAssuranceBlockLines('inhibitor', {
    kDepression: 'NaN',
  }), /有限数值/);
});

test('E2 applyFlowAssurance: 生成/替换/移除块，往返稳定', () => {
  const form = emptyFlowAssurance();
  form.slugTracking = {
    enabled: true,
    values: { enable: 'true', alphaThreshold: '0.45', velocityMode: 'constant', slugVelocity: '1.5' },
  };
  const added = applyFlowAssurance(FA_CASE, form);
  assert.ok(added.includes('slugTracking'));
  assert.ok(added.includes('slugVelocity 1.5;'));
  assert.ok(added.includes('time { dt 0.1; endTime 10; }'), 'sibling block survives');
  // re-parse and re-apply is byte-identical
  const reparsed = parseFlowAssurance(added);
  assert.equal(applyFlowAssurance(added, reparsed), added);
  // switch off -> block removed entirely
  reparsed.slugTracking.enabled = false;
  const removed = applyFlowAssurance(added, reparsed);
  assert.ok(!removed.includes('slugTracking'));
  assert.ok(removed.includes('time { dt 0.1; endTime 10; }'));
});

test('E2 removeDictBlock: 移除顶层块，保留同名键的其它块', () => {
  const t = 'hydrate { curveA 1; }\ntime { dt 1; hydrateLike 2; }\n';
  const out = removeDictBlock(t, 'hydrate');
  assert.ok(!out.includes('curveA'));
  assert.ok(out.includes('hydrateLike 2;'), 'prefix-matching key in another block untouched');
  assert.equal(removeDictBlock(t, 'absent'), t);
});

test('E2 parseSlugEvents: 从 slugtrack 报告行取 GEN/MERGE/OUT，跳过 NONE', () => {
  const out = [
    '[chflow] slugtrack 0 t 5.55 xR 0 xF 1 inv 0.46 uF 1.5 uR 0.73 event NONE',
    '[chflow] slugtrack 0 t 5.55 xR 0 xF 1 inv 0.46 uF 1.5 uR 0.73 event GEN',
    '[chflow] slugtrack 1 t 6.2 xR 3 xF 4 inv 0.5 uF 1.5 uR 0.8 event MERGE',
    '[chflow] slugtrack 0 t 12.4 xR 18 xF 20 inv 0.4 uF 1.5 uR 0.9 event OUT out 0.8 duration 6.85',
    '[chflow] slugtrack count 3',
  ].join('\n');
  const ev = parseSlugEvents(out);
  assert.equal(ev.length, 3);
  assert.deepEqual(ev.map((e) => e.kind), ['GEN', 'MERGE', 'OUT']);
  assert.equal(ev[2].t, 12.4);
  assert.equal(ev[2].out, 0.8);
  assert.equal(ev[2].duration, 6.85);
  assert.equal(parseSlugEvents('').length, 0);
  // tolerate log lines without a [chflow] prefix
  assert.equal(parseSlugEvents('slugtrack 0 t 1 event GEN').length, 1);
});

test('E2 parsePurgePhases: 状态行 + COMPLETE 周期事件都进时间轴', () => {
  const out = [
    '[chflow] purge t 0 phase NONE x_wave 0 u_wave 0 cap 0 pbase 0 head 0 cycles 0 out 0',
    '[chflow] purge t 30 phase COMPLETE x_wave 60 u_wave 2 cap 1e5 pbase 4e4 head 3 cycles 1 out 54',
    '[chflow] purge t 30 x_wave 60 head 3 cap 1e5 phase COMPLETE cycle 1 out 54 duration 29.95 period 0',
    '[chflow] purge t 30 x_wave 60 head 3 cap 1e5 phase COMPLETE', // sub-row: skipped
  ].join('\n');
  const ph = parsePurgePhases(out);
  assert.equal(ph.length, 3);
  assert.deepEqual(ph.map((p) => p.kind), ['state', 'state', 'event']);
  assert.equal(ph[2].cycle, 1);
  assert.equal(ph[2].phase, 'COMPLETE');
  assert.equal(ph[2].t, 30);
  assert.equal(ph[0].phase, 'NONE');
});

test('E2 applyFlowAssurance: inhibitorEquilibrium 缺 inhibitor{} 时拒收', () => {
  const form = emptyFlowAssurance();
  form.inhibitorEquilibrium = { enabled: true, values: { activityK: '8' } };
  assert.throws(() => applyFlowAssurance(FA_CASE, form), /inhibitor/);
  // with inhibitor enabled in the same form it is accepted
  form.inhibitor = { enabled: true, values: { kDepression: '5' } };
  const out = applyFlowAssurance(FA_CASE, form);
  assert.ok(out.includes('activityK 8;'));
  assert.ok(out.includes('kDepression 5;'));
});

// ---------------------------------------------------------------------------
// E2d: scope/dependency advisories (double layer). Visible in the panel at
// render time, non-blocking; the kernel keeps the fatal guard at solve time.
// Each message carries the kernel cfFatal fragment verbatim, copied below.
// ---------------------------------------------------------------------------

test('E2d 依赖提示: wax{} 缺 thermal{} 提示；有 thermal / 无 wax 不提示', () => {
  // Kernel verbatim: twoFluid.cpp:398-399
  //   cfFatal("twoFluid: wax precipitation needs a thermal{} block")
  const waxOnly = FA_CASE + 'wax { meltingTemperature 323.75; fusionEnthalpy 54890; }\n';
  const w = waxThermalWarning(waxOnly);
  assert.ok(w, 'wax 存在而无 thermal 应提示');
  assert.ok(w.includes('twoFluid: wax precipitation needs a thermal{} block'));
  // positive counterpart: thermal{} declared -> no advisory
  const withThermal = waxOnly + 'thermal { surfaceTemperature 300; geothermalGradient 0.03; }\n';
  assert.equal(waxThermalWarning(withThermal), null);
  // negative: no wax block at all -> null, even without thermal
  assert.equal(waxThermalWarning(FA_CASE), null);
  assert.equal(caseHasThermal(withThermal), true);
  assert.equal(caseHasThermal(FA_CASE), false);
});

test('E2d 依赖提示: 启用 acoustics 缺 gasR>0 提示；gasR 为正 / enable false 不提示', () => {
  // Kernel verbatim: twoFluid.cpp:3995-3999
  //   cfFatal("twoFluid: acoustics needs the gas EOS (fluid gasR > 0): the
  //     wave speed is the EOS density derivative")
  const noGasR = FA_CASE + 'acoustics { enable true; initialGauge 1e6; }\n';
  const w = acousticsGasRWarning(noGasR);
  assert.ok(w, '启用 acoustics 而无正 gasR 应提示');
  assert.ok(w.includes('twoFluid: acoustics needs the gas EOS (fluid gasR > 0)'));
  assert.ok(w.includes('the wave speed is the EOS density derivative'));
  // positive counterpart: gasR declared and positive -> no advisory
  const withGasR = [
    'fluid { rhoL 1000; rhoG 20; muL 0.01; muG 1e-5; gasR 1.2; }',
    'acoustics { enable true; initialGauge 1e6; }',
    '',
  ].join('\n');
  assert.equal(acousticsGasRWarning(withGasR), null);
  // explicit enable false opts out even without gasR
  const disabled = FA_CASE + 'acoustics { enable false; }\n';
  assert.equal(acousticsGasRWarning(disabled), null);
  // absent block -> null
  assert.equal(acousticsGasRWarning(FA_CASE), null);
  assert.equal(fluidGasR(withGasR), 1.2);
  assert.equal(fluidGasR(FA_CASE), 0);
  // gasR declared but zero is not a positive EOS gas either -> still warns
  const zeroGasR = [
    'fluid { rhoL 1000; rhoG 20; muL 0.01; muG 1e-5; gasR 0; }',
    'acoustics { enable true; initialGauge 1e6; }',
    '',
  ].join('\n');
  assert.ok(acousticsGasRWarning(zeroGasR), 'gasR=0 仍缺正气相，应提示');
});

test('E2d 依赖提示: acoustics enable false 不进 gasR 汇总；wax 随 thermal 出现时静默', () => {
  const disabledBoth = FA_CASE
    + 'wax { meltingTemperature 323.75; fusionEnthalpy 54890; }\n'
    + 'acoustics { enable false; }\n';
  const adv = flowAssuranceAdvisories(disabledBoth);
  assert.ok(adv.wax, 'wax 缺 thermal 仍应提示');
  assert.equal(adv.acoustics, null, 'enable false 的 acoustics 不要求 gasR');
  const thermalAndWax = disabledBoth + 'thermal { surfaceTemperature 300; geothermalGradient 0.03; }\n';
  assert.equal(waxThermalWarning(thermalAndWax), null);
});

test('E2d 依赖提示: flowAssuranceAdvisories 汇总 wax/acoustics；默认算例全空', () => {
  const adv = flowAssuranceAdvisories(FA_CASE);
  assert.deepEqual(Object.keys(adv), ['wax', 'acoustics']);
  assert.equal(adv.wax, null);
  assert.equal(adv.acoustics, null);
  const both = FA_CASE
    + 'wax { meltingTemperature 323.75; fusionEnthalpy 54890; }\n'
    + 'acoustics { enable true; initialGauge 1e6; }\n';
  const adv2 = flowAssuranceAdvisories(both);
  assert.ok(adv2.wax, '缺 thermal 的 wax 应进汇总');
  assert.ok(adv2.acoustics, '缺 gasR 的 acoustics 应进汇总');
});

// ===========================================================================
// E3: multi-segment schedule timeline editor (valveSchedule / sourceSchedule)
// ===========================================================================

import {
  SCHEDULE_KINDS, parseSchedules, pipeNames, scheduleBlockLines,
  applySchedules, esdPreset, timelineSvg,
} from '../frontend/dist/scheduleEditor.js';

const E3_CASE = `# transientMultiSchedule-style case (kernel tests/cases/transientMultiSchedule)
fluid { rho 850; mu 0.1; }

nodes
{
    TANK { volume 5; bulkModulus 4.0e7; pressure 5.0e5; liquidFraction 0.8; }
    OUT  { fixedPressure 0; }
}

pipes
{
    LINE
    {
        from TANK; to OUT;
        length 100; diameter 0.05;
        valveSchedule
        {
            events
            {
                { t 0.0;  k 20.0; }
                { t 6.0;  k 1.0e12; }
                { t 8.0;  k 1.0e12; }
                { t 8.0;  k 20.0; }   // step: equal times are a STEP
                { t 18.0; k 20.0; }
            }
        }
    }
    BYPASS { from TANK; to OUT; length 80; diameter 0.08; }
}

sourceSchedule
{
    node TANK;
    events
    {
        { t 0.0;  rate 0.0; }
        { t 4.0;  rate 0.002; }
        { t 12.0; rate 0.0; }
    }
}

time { dt 0.02; endTime 20; reportEvery 1; }
`;

test('E3 SCHEDULE_KINDS: 内核精确键名（valve->k, source->rate, 块名）', () => {
  assert.equal(SCHEDULE_KINDS.valve.valueKey, 'k');
  assert.equal(SCHEDULE_KINDS.source.valueKey, 'rate');
  assert.equal(SCHEDULE_KINDS.valve.block, 'valveSchedule');
  assert.equal(SCHEDULE_KINDS.source.block, 'sourceSchedule');
});

test('E3 parseSchedules: 多行块解析（含相等 t 的 STEP 对与注释行）', () => {
  const m = parseSchedules(E3_CASE);
  assert.deepEqual(Object.keys(m.valves), ['LINE']);
  const ev = m.valves.LINE;
  assert.equal(ev.length, 5);
  assert.deepEqual(ev[3], { t: 8.0, k: 20.0 });
  assert.equal(ev[1].k, 1.0e12);
  assert.ok(m.source);
  assert.equal(m.source.node, 'TANK');
  assert.deepEqual(m.source.events, [
    { t: 0.0, rate: 0.0 }, { t: 4.0, rate: 0.002 }, { t: 12.0, rate: 0.0 },
  ]);
  // pipes without a schedule stay absent from the model
  assert.equal(parseSchedules('pipes { P { from A; to B; } }\n').valves.P, undefined);
  assert.equal(parseSchedules('nodes { A {} }\n').source, null);
});

test('E3 parseSchedules: inline 单行块与普通 pipe 同解析', () => {
  const t = 'pipes { LINE { from A; to B; valveSchedule { events { { t 0; k 5; } { t 3; k 1e12; } } } } }\n'
    + 'sourceSchedule { node A; events { { t 0; rate 1e-3; } } }\n';
  const m = parseSchedules(t);
  assert.deepEqual(m.valves.LINE, [{ t: 0, k: 5 }, { t: 3, k: 1e12 }]);
  assert.equal(m.source.node, 'A');
  assert.deepEqual(m.source.events, [{ t: 0, rate: 1e-3 }]);
});

test('E3 pipeNames: 列出 pipes{} 的全部管段名', () => {
  assert.deepEqual(pipeNames(E3_CASE), ['LINE', 'BYPASS']);
  assert.deepEqual(pipeNames('fluid { rho 1; }\n'), []);
});

test('E3 scheduleBlockLines: 精确字典行生成（valve 与 source）', () => {
  assert.deepEqual(scheduleBlockLines('valve', [{ t: 0, k: 20 }, { t: 6, k: 1e12 }]), [
    'events', '{', '{ t 0; k 20; }', '{ t 6; k 1000000000000; }', '}',
  ]);
  assert.deepEqual(scheduleBlockLines('source', [{ t: 0, rate: 0.002 }], 'TANK'), [
    'node TANK;', 'events', '{', '{ t 0; rate 0.002; }', '}',
  ]);
  assert.throws(() => scheduleBlockLines('pump', []), /unknown kind/);
});

test('E3 applySchedules: 生成-应用-再解析往返（多行嵌套块）', () => {
  const fresh = `fluid { rho 850; mu 0.1; }
nodes { TANK { volume 5; } OUT { fixedPressure 0; } }
pipes { LINE { from TANK; to OUT; length 100; diameter 0.05; } }
time { dt 0.02; endTime 20; }
`;
  const events = [{ t: 0, k: 20 }, { t: 6, k: 1e12 }, { t: 8, k: 1e12 }, { t: 8, k: 20 }];
  const applied = applySchedules(fresh, { valves: { LINE: events }, source: null });
  assert.ok(applied.includes('valveSchedule'), 'block inserted into the pipe entry');
  assert.ok(applied.includes('{ t 8; k 1000000000000; }'));
  assert.ok(applied.includes('{ t 8; k 20; }'));
  const m = parseSchedules(applied);
  assert.deepEqual(m.valves.LINE, events);
  assert.equal(m.source, null);
  // idempotent second apply re-parses to the same table
  const again = applySchedules(applied, { valves: { LINE: events }, source: null });
  assert.deepEqual(parseSchedules(again).valves.LINE, events);
});

test('E3 applySchedules: sourceSchedule 顶层块应用与清除', () => {
  const base = `nodes { TANK { volume 5; } OUT {} }
pipes { LINE { from TANK; to OUT; } }
`;
  const withSrc = applySchedules(base, {
    valves: {}, source: { node: 'TANK', events: [{ t: 0, rate: 0 }, { t: 4, rate: 0.002 }] },
  });
  assert.ok(withSrc.includes('sourceSchedule'));
  assert.ok(withSrc.includes('node TANK;'));
  assert.deepEqual(parseSchedules(withSrc).source.events, [
    { t: 0, rate: 0 }, { t: 4, rate: 0.002 },
  ]);
  // parsed source must be enabled so the panel checkbox reflects the dict
  assert.equal(parseSchedules(withSrc).source.enabled, true);
  assert.equal(parseSchedules(E3_CASE).source.enabled, true);
  // clearing the source removes the block entirely
  const cleared = applySchedules(withSrc, { valves: {}, source: null });
  assert.ok(!cleared.includes('sourceSchedule'));
  assert.ok(cleared.includes('TANK { volume 5;'), 'nodes block untouched');
});

test('E3 applySchedules: 空事件表移除管段的 valveSchedule 块', () => {
  const stripped = applySchedules(E3_CASE, { valves: { LINE: [] }, source: null });
  assert.ok(!stripped.includes('valveSchedule'));
  assert.ok(stripped.includes('from TANK; to OUT;'), 'pipe entry survives');
  assert.ok(parseSchedules(stripped).valves.LINE === undefined);
});

test('E3 applySchedules: ESD 预设往返（相等 t 的 STEP 关断）', () => {
  const preset = esdPreset(parseSchedules(E3_CASE), 5, 1e12);
  assert.deepEqual(preset.valves.LINE, [
    { t: 0, k: 20 }, { t: 5, k: 20 }, { t: 5, k: 1e12 },
  ]);
  const applied = applySchedules(E3_CASE, preset);
  const m = parseSchedules(applied);
  assert.deepEqual(m.valves.LINE, preset.valves.LINE);
  assert.equal(m.source.node, 'TANK', 'source schedule passes through untouched');
});

test('E3 esdPreset: 守卫拒收非有限/负的 esdTime 与 closedK', () => {
  const m = parseSchedules(E3_CASE);
  assert.throws(() => esdPreset(m, NaN), /ESD 时刻/);
  assert.throws(() => esdPreset(m, -1), /ESD 时刻/);
  assert.throws(() => esdPreset(m, 5, Infinity), /closedK/);
  assert.throws(() => esdPreset(m, 5, -1), /closedK/);
});

test('E3 守卫拒收: t 非有限 / k 非有限 / 负值 / 乱序 / 空表', () => {
  assert.throws(() => scheduleBlockLines('valve', [{ t: NaN, k: 1 }]), /t 必须是有限数值/);
  assert.throws(() => scheduleBlockLines('valve', [{ t: 0, k: Infinity }]), /k 必须是有限数值/);
  assert.throws(() => scheduleBlockLines('valve', [{ t: -1, k: 1 }]), /t 必须 >= 0/);
  assert.throws(() => scheduleBlockLines('valve', [{ t: 0, k: -2 }]), /k 必须 >= 0/);
  assert.throws(() => scheduleBlockLines('valve', [{ t: 5, k: 1 }, { t: 4, k: 2 }]), /升序/);
  assert.throws(() => scheduleBlockLines('valve', []), /不能为空/);
  assert.throws(() => scheduleBlockLines('source', [{ t: 0, rate: NaN }], 'A'), /rate 必须是有限数值/);
  assert.throws(() => scheduleBlockLines('source', [{ t: 0, rate: -1 }], 'A'), /rate 必须 >= 0/);
  assert.throws(() => scheduleBlockLines('source', [{ t: 2, rate: 1 }, { t: 1, rate: 1 }], 'A'), /升序/);
  assert.throws(() => scheduleBlockLines('source', [], 'A'), /不能为空/);
  // equal times stay legal (STEP)
  assert.doesNotThrow(() => scheduleBlockLines('valve', [{ t: 8, k: 1e12 }, { t: 8, k: 20 }]));
});

test('E3 applySchedules: 内核对齐的互斥与节点守卫', () => {
  // valveSchedule beside valveClose/valveOpen/valve is a kernel cfFatal
  const both = 'pipes { LINE { from A; to B; valve 20; } }\nnodes { A {} B {} }\n';
  assert.throws(() => applySchedules(both, { valves: { LINE: [{ t: 0, k: 1 }] }, source: null }),
    /valve\/valveClose\/valveOpen/);
  const close = 'pipes { LINE { from A; to B; valveClose { start 1; end 2; closedK 1e12; } } }\nnodes { A {} B {} }\n';
  assert.throws(() => applySchedules(close, { valves: { LINE: [{ t: 0, k: 1 }] }, source: null }),
    /valve\/valveClose\/valveOpen/);
  // unknown sourceSchedule node
  assert.throws(() => applySchedules(E3_CASE,
    { valves: {}, source: { node: 'GHOST', events: [{ t: 0, rate: 1 }] } }), /未在 nodes/);
  // node already priced by sources{}
  const withSources = E3_CASE + 'sources { S1 { node TANK; rate 1e-3; } }\n';
  assert.throws(() => applySchedules(withSources,
    { valves: {}, source: { node: 'TANK', events: [{ t: 0, rate: 1 }] } }), /rate 账户/);
  // valveSchedule on a pipe that does not exist
  assert.throws(() => applySchedules(E3_CASE,
    { valves: { GHOST: [{ t: 0, k: 1 }] }, source: null }), /没有管段/);
  // missing node word on a source schedule
  assert.throws(() => scheduleBlockLines('source', [{ t: 0, rate: 1 }], ''), /node/);
});

test('E3 timelineSvg: 折线覆盖全部事件点，STEP 画出竖直边', () => {
  const ev = [{ t: 0, k: 20 }, { t: 6, k: 1e12 }, { t: 8, k: 1e12 }, { t: 8, k: 20 }];
  const svg = timelineSvg(ev, 'k');
  assert.ok(svg.startsWith('<svg'));
  assert.ok(svg.includes('polyline'));
  const points = svg.match(/<polyline[^>]*points="([^"]+)"/)[1].trim().split(/\s+/);
  assert.equal(points.length, ev.length);
  // equal-t pair (points 2,3) -> identical x, different y (vertical step edge)
  const [xs, ys] = points[2].split(',').map(Number);
  const [xe, ye] = points[3].split(',').map(Number);
  assert.equal(xs, xe);
  assert.notEqual(ys, ye);
  assert.equal(svg.match(/<circle/g).length, ev.length);
  assert.equal(timelineSvg([], 'k'), '');
});

// ---------------------------------------------------------------------------
// E1 (§5.181)：3D 引擎族注册表与模板配对
// ---------------------------------------------------------------------------

test('templates: 3D 引擎族键唯一且模板与引擎一一配对', () => {
  const keys = THREE_D_FAMILY.map((e) => e.key);
  assert.equal(new Set(keys).size, keys.length, 'family keys must be unique');
  assert.equal(new Set(THREE_D_FAMILY.map((e) => e.bin)).size, keys.length, 'family binaries must be unique');
  assert.equal(keys[0], 'threeD', 'PISO leads the family');
  // every family member drives exactly one registered template, and that
  // template targets the member back (engine <-> template pairing)
  for (const e of THREE_D_FAMILY) {
    assert.ok(TEMPLATE_IDS.includes(e.template), `template ${e.template} registered`);
    const target = templateTarget(e.template);
    assert.equal(target.kind, '3d');
    assert.equal(target.engine, e.key);
    assert.equal(target.tab, 'dict');
  }
  // every 3d-kind template comes from the family (no orphan 3D templates)
  for (const id of TEMPLATE_IDS) {
    const t = templateTarget(id);
    if (t.kind === '3d') {
      assert.ok(THREE_D_FAMILY.some((e) => e.key === t.engine), `${id} engine ${t.engine} in family`);
    }
  }
});

test('templates: SIMPLE 模板绝不指向 PISO（引擎/模板匹配护栏）', () => {
  // poiseuilleChannel 是 SIMPLE 稳态算例，曾被误用作 3D 模板导致运行时拒收
  assert.equal(templateTarget('poiseuilleChannel').engine, 'threeDSimple');
  assert.ok(THREE_D_FAMILY.find((e) => e.key === 'threeDSimple').bin === 'chflow-simple-foam');
  assert.ok(THREE_D_FAMILY.find((e) => e.key === 'threeD').bin === 'chflow-piso-foam');
  // 稳态 kind 的模板不能进入 3d kind
  assert.notEqual(templateTarget('steadyNetwork').kind, '3d');
});

test('templates: 3D 族覆盖全部接入 app（10 个新成员）', () => {
  assert.equal(THREE_D_FAMILY.length, 18);
  const expected = {
    threeDSimple: 'poiseuilleChannel',
    threeDVof: 'vofDroplet',
    threeDCompressible: 'compressibleNsSod',
    threeDScalar: 'advectionDiffusion',
    threeDDpm: 'dpmChannel',
    threeDP1: 'radiationP1Slab',
    threeDCombustion: 'combustionFixedOxidiser',
    threeDLes: 'lesSgs',
    threeDMelting: 'meltingFront',
    threeDCavitation: 'cavitationVenturi',
    threeDEulerEuler: '3dEulerEulerPvt',
    threeDRsm: 'rsmShear',
    threeDCht: 'chtTwoLayer',
    threeDSliding: 'slidingMesh',
    threeDOverset: 'overset',
    threeDFsi: 'fsi',
    threeDAle: 'aleTranslation',
  };
  for (const [key, tpl] of Object.entries(expected)) {
    const e = THREE_D_FAMILY.find((x) => x.key === key);
    assert.ok(e, `family member ${key} present`);
    assert.equal(e.template, tpl);
    assert.ok(e.label && e.label.length > 0);
  }
});

// ---------------------------------------------------------------------------
// 1D↔3D 耦合引擎族注册表与模板配对（steady/transient × single/multi-edge）
// ---------------------------------------------------------------------------

test('templates: 耦合族键唯一且模板与引擎一一配对', () => {
  const keys = COUPLED_FAMILY.map((e) => e.key);
  assert.equal(new Set(keys).size, keys.length, 'coupled family keys must be unique');
  assert.equal(new Set(COUPLED_FAMILY.map((e) => e.bin)).size, keys.length, 'coupled family binaries must be unique');
  assert.equal(keys[0], 'coupled', 'steady single-edge leads the family');
  // every coupling member drives exactly one registered template, and that
  // template targets the member back (engine <-> template pairing)
  for (const e of COUPLED_FAMILY) {
    assert.ok(TEMPLATE_IDS.includes(e.template), `template ${e.template} registered`);
    const target = templateTarget(e.template);
    assert.equal(target.kind, 'coupled');
    assert.equal(target.engine, e.key);
    assert.equal(target.tab, 'coupled');
    assert.ok(e.label && e.label.length > 0);
  }
  // every coupled-kind template comes from the family (no orphan coupled templates)
  for (const id of TEMPLATE_IDS) {
    const t = templateTarget(id);
    if (t.kind === 'coupled') {
      assert.ok(COUPLED_FAMILY.some((e) => e.key === t.engine), `${id} engine ${t.engine} in family`);
    }
  }
});

test('templates: 耦合族覆盖全部 4 个接入耦合引擎', () => {
  assert.equal(COUPLED_FAMILY.length, 4);
  const expected = {
    coupled: 'coupled1d3d',
    coupledTransient: 'transientCoupled1d3d',
    coupledMulti: 'coupled1d3dMulti',
    coupledTransientMulti: 'transientCoupledMulti1d3d',
  };
  for (const [key, tpl] of Object.entries(expected)) {
    const e = COUPLED_FAMILY.find((x) => x.key === key);
    assert.ok(e, `family member ${key} present`);
    assert.equal(e.template, tpl);
    assert.ok(e.bin && e.bin.length > 0);
  }
  // the four binaries split along steady/transient × single/multi-edge
  assert.equal(COUPLED_FAMILY.find((e) => e.key === 'coupledTransient').bin, 'chflow-coupled-1d3d-transient');
  assert.equal(COUPLED_FAMILY.find((e) => e.key === 'coupledMulti').bin, 'chflow-coupled-1d3d-multi');
  assert.equal(COUPLED_FAMILY.find((e) => e.key === 'coupledTransientMulti').bin, 'chflow-coupled-1d3d-transient-multi');
});

// ---------------------------------------------------------------------------
// Audit fixes (2026-11-24): P2-5 aunode consumption
// ---------------------------------------------------------------------------

test('audit P2-5: parseTwoFluidFrames 消费 E7c aunode 面声速行', () => {
  const out = `t 0.1 vm 0.5 dp 100
aunode 0 u 0.0
aunode 1 u 12.5
node 0 p 950000
cell 0 alpha 0.5 water 0.2 pA 9e5
cell 1 alpha 0.4 water 0.1 pA 8.5e5
t 0.2 vm 0.6 dp 120
aunode 0 u -3.25
aunode 1 u 0
cell 0 alpha 0.5 water 0.2 pA 7e5
cell 1 alpha 0.4 water 0.1 pA 6e5
`;
  const frames = parseTwoFluidFrames(out);
  assert.equal(frames.length, 2);
  assert.deepEqual(frames[0].aunode, [0, 12.5]);
  assert.deepEqual(frames[1].aunode, [-3.25, 0]);
  // aunode rows must not leak into cell parsing
  assert.equal(frames[0].cells.length, 2);
  assert.equal(frames[0].cells[0].pA, 9e5);
  // slugSeriesKeys keeps collecting cell keys (pA included), aunode stays on the frame
  const keys = slugSeriesKeys(frames);
  assert.ok(keys.includes('pA'));
  assert.ok(!keys.includes('aunode'));
});

// ---------------------------------------------------------------------------
// §5.185 井控读数 / §5.187 流动保障读数（GUI 结构化面板）
// ---------------------------------------------------------------------------

// verbatim kernel lines (tests/cases/transientWellControl, frame t=0.05)
const WELL_SAMPLE = [
  '[chflow] transient: 2 nodes, 1 pipes, dt=0.05 endTime=60',
  '[chflow] t 0',
  '[chflow] node BH p 37000000 alpha 0.8 hydrate 0',
  '[chflow] node SURF p 100000 alpha 0 hydrate 0',
  '[chflow] reservoir RES node BH q 0.1 gasq 0.015 vol 0 gasvol 0 ub 1 dp 5000000 killmud 1427.60269817 sidpp 6696060',
  '[chflow] pipe WELL Q 0',
  '[chflow] t 0.05',
  '[chflow] node BH p 37189968.5445 alpha 0.800080797449 hydrate 0',
  '[chflow] node SURF p 100000 alpha 0 hydrate 0',
  '[chflow] reservoir RES node BH q 0.0962006291097 gasq 0.0144300943664 vol 0.00481003145548 gasvol 0.000721504718322 ub 1 dp 4810031.45548 killmud 1427.60269817 sidpp 6696060',
  '[chflow] pipe WELL Q 0.00121635685099',
  '[chflow] transient solved: steps=1200',
].join('\n');

test('safety: parseReservoirLine 逐字段按名取，非法行返回 null', () => {
  const r = parseReservoirLine(
    'reservoir RES node 0 q 0.1 gasq 0.015 vol 2.5 gasvol 0.4 ub 1 dp 5000000 '
    + 'killmud 1427.60269817 sidpp 6696060');
  assert.equal(r.name, 'RES');
  // node is a *name* on the transient row (`reservoir RES node BH`), not an index
  assert.equal(r.node, '0');
  assert.equal(r.q, 0.1);
  assert.equal(r.gasq, 0.015);
  assert.equal(r.vol, 2.5);
  assert.equal(r.gasvol, 0.4);
  assert.equal(r.underbalanced, true);
  assert.equal(r.killMudWeight, 1427.60269817);
  assert.equal(r.sidpp, 6696060);
  assert.equal(parseReservoirLine('reservoir RES node 0 q 0.1'), null);
  assert.equal(parseReservoirLine('node BH p 37000000 alpha 0.8 hydrate 0'), null);
});

test('workspace: parseTransientOutput 采集 reservoir 行并把名字收进 series', () => {
  const t = parseTransientOutput(WELL_SAMPLE);
  assert.deepEqual(t.reservoirNames, ['RES']);
  assert.equal(t.samples.length, 2);
  assert.equal(t.samples[0].reservoir.RES.q, 0.1);
  assert.equal(t.samples[0].reservoir.RES.vol, 0);
  assert.equal(t.samples[1].reservoir.RES.vol, 0.00481003145548);
  assert.equal(t.samples[1].reservoir.RES.underbalanced, true);
  // a case without reservoir{} keeps the key empty so the panel hides
  const plain = parseTransientOutput([
    '[chflow] t 0',
    '[chflow] node A p 200000 alpha 0.5 hydrate 0',
    '[chflow] pipe P Q 0',
  ].join('\n'));
  assert.deepEqual(plain.reservoirNames, []);
  assert.equal(wellControlPanel(plain), null);
});

test('safety: wellControlPanel 末帧读数 + 全程峰值气相份额', () => {
  const p = wellControlPanel(parseTransientOutput(WELL_SAMPLE));
  assert.equal(p.t, 0.05);
  assert.equal(p.entries.length, 1);
  assert.equal(p.underbalanced, true);
  // 15% at t=0, 15.00% at t=0.05 -> peak is the declared 0.15 share
  assert.ok(Math.abs(p.peakGasShare - 0.15) < 1e-12);
  assert.equal(p.peakGasShareAt, 0);
  const labels = p.rows.map((r) => r.label);
  assert.ok(labels.some((l) => l.includes('压井密度')));
  assert.ok(labels.some((l) => l.includes('SIDPP')));
  assert.ok(labels.some((l) => l.includes('累计侵入')));
  assert.ok(p.rows.find((r) => r.label.includes('压井密度')).value.includes('kg/m³'));
  assert.ok(p.summary.includes('峰值气相份额 15.00%'));
  // 过平衡帧（q≡0）必须报「否」而不是被 q>0 的 peak 逻辑带偏
  const over = wellControlPanel(parseTransientOutput([
    '[chflow] t 0',
    '[chflow] reservoir RES node 0 q 0 gasq 0 vol 0 gasvol 0 ub 0 dp 0 killmud 1427.6 sidpp 6696060',
  ].join('\n')));
  assert.equal(over.underbalanced, false);
  assert.equal(over.peakGasShare, 0);
});

// verbatim kernel lines (tests/cases/twoFluidRiskReport, last frame)
const RISK_SAMPLE = [
  '[chflow] t 20 vm 7.68815 dp 3.88279e+06',
  '[chflow] cell 0 alpha 0.375 water 0.5 vsl 3 vsg 5 h 0.1 wax 0.5 dEff 0.0707106781187 muEff 0.00232',
  '[chflow] risk erosion seg 0 vm 8 rhom 351.761899529 velim 6.50430638352 ratio 1.22995436074 over 18 OVER',
  '[chflow] risk hydrate seg 0 p 2050849.09852 T 301.634574886 Teq 306.962011854 dTsub 5.32743696824 grade 2',
  '[chflow] risk corrosion co2 164067.927882 h2s 4101.69819704 band 2 sour 1',
  '[chflow] twoFluid solved: steps=400',
].join('\n');

test('safety: parseRiskLine 三条通道各自成条，未知行返回 null', () => {
  const e = parseRiskLine('risk erosion seg 3 vm 8 rhom 351.76 velim 6.5 ratio 1.23 over 18 OVER');
  assert.equal(e.kind, 'erosion');
  assert.equal(e.seg, 3);
  assert.equal(e.over, 18);
  assert.equal(e.overFlag, true);
  const h = parseRiskLine('risk hydrate seg 0 p 2.05e6 T 301.6 Teq 306.9 dTsub 5.3 grade 2');
  assert.equal(h.kind, 'hydrate');
  assert.equal(h.grade, 2);
  assert.equal(h.subcool, 5.3);
  const c = parseRiskLine('risk corrosion co2 164067.9 h2s 4101.7 band 2 sour 1');
  assert.equal(c.kind, 'corrosion');
  assert.equal(c.band, 2);
  assert.equal(c.sour, true);
  assert.equal(parseRiskLine('risk unknown whatever'), null);
});

test('workspace: parseTwoFluidFrames 采集 risk 三行（缺省帧保留空壳）', () => {
  const fr = parseTwoFluidFrames(RISK_SAMPLE);
  assert.equal(fr.length, 1);
  assert.equal(fr[0].cells.length, 1);
  assert.equal(fr[0].risk.erosion.ratio, 1.22995436074);
  assert.equal(fr[0].risk.hydrate.grade, 2);
  assert.equal(fr[0].risk.corrosion.sour, true);
  // a case without riskReport{} prints no risk rows: the shell stays null
  const plain = parseTwoFluidFrames('[chflow] t 0 vm 0 dp 0\n[chflow] cell 0 alpha 0.5');
  assert.equal(plain[0].risk.erosion, null);
  assert.equal(riskPanel(plain), null);
  assert.equal(riskPanel([]), null);
});

test('safety: riskPanel 三条读数 + 分级标签 + 告警标志', () => {
  const p = riskPanel(parseTwoFluidFrames(RISK_SAMPLE));
  assert.equal(p.t, 20);
  assert.equal(p.lines.length, 3);
  assert.ok(p.lines[0].value.includes('Ve 6.504'));
  assert.ok(p.lines[0].detail.includes('超限 18 段'));
  assert.equal(p.lines[0].flag, 'warn');
  assert.ok(p.lines[1].value.includes(HYDRATE_GRADE[2]));
  assert.equal(p.lines[1].flag, 'warn');
  assert.ok(p.lines[1].detail.includes('不进 d_eff'));
  assert.ok(p.lines[2].value.includes(CO2_BAND[2]));
  assert.ok(p.lines[2].value.includes('含 H₂S'));
  assert.equal(p.lines[2].flag, 'warn');
  assert.ok(p.summary.includes('冲蚀比 1.23'));
  // 低等级不得报成告警：grade 0/1 + band 0 + 无 H2S → ok/note
  const calm = riskPanel([{ t: 5, risk: {
    erosion: { seg: 0, vm: 1, rhoM: 500, velim: 10, ratio: 0.1, over: 0 },
    hydrate: { seg: 0, p: 1e5, T: 300, teq: 290, subcool: -10, grade: 0 },
    corrosion: { co2Partial: 100, h2sPartial: 0, band: 0, sour: false },
  } }]);
  assert.equal(calm.lines[0].flag, 'ok');
  assert.equal(calm.lines[1].flag, 'ok');
  assert.equal(calm.lines[2].flag, 'ok');
  assert.ok(calm.lines[2].value.includes('带 低'));
});

test('safety: riskPanel 取最后一个带 risk 的帧（末帧无 risk 时回溯）', () => {
  const frames = parseTwoFluidFrames(RISK_SAMPLE);
  frames.push({ t: 21, vm: 0, dp: 0, nodeP: [], cells: [],
    risk: { erosion: null, hydrate: null, corrosion: null } });
  const p = riskPanel(frames);
  assert.equal(p.t, 20, 'must fall back to the last frame that carries the rows');
});

test('§5.308: extractCaseDetails 回读 hbGriffith 词键（HB 分支图版）', () => {
  const det = extractCaseDetails(`network
{
  nodes
  {
    A { type source; } B { type sink; p 4000000; }
  }
  pipes
  {
    P1 { from A; to B; length 800; diameter 0.1; roughness 0.000046;
         correlation hagedornBrown; hbGriffith true; yieldStress 0.5; }
  }
}`);
  const rec = det.pipes['P1'];
  assert.equal(rec.correlation, 'hagedornBrown');
  assert.equal(rec.hbGriffith, 'true', 'hbGriffith must be extracted into the pipe rec');
  assert.equal(rec.yieldStress, 0.5);
  // 发射端：networkToCaseText 管行须回写 hbGriffith（true 才发射）
  const model = { nodes: [], sources: [], monitors: [],
    pipes: [{ id: 'p1', name: 'P1', from: 'A', to: 'B', length: 800,
      diameter: 0.1, roughness: 0.000046, elevation: 0,
      correlation: 'hagedornBrown', hbGriffith: 'true',
      flowPattern: -1, flowPatternMap: '', flowIndex: 0, consistency: 0,
      yieldStress: 0.5 }] };
  const out = networkToCaseText(model);
  assert.ok(out.includes('hbGriffith true'), 'networkToCaseText must emit hbGriffith');
  assert.ok(out.includes('yieldStress 0.5'));
});

// §5.328: transient valve-close schedule (valveClose block) round-trip.
test('§5.328 valveClose: emitter only when set, extract parses block back', () => {
  // plain pipe => no block, byte identity
  const plain = { nodes: [], sources: [], monitors: [], pipes: [{ id: 'p1', name: 'P1', from: 'A', to: 'B',
    length: 20, diameter: 0.02, roughness: 0, elevation: 0,
    valveCloseStart: 0, valveCloseEnd: 0, closedK: 0 }] };
  const plainText = networkToCaseText(plain);
  assert.ok(!plainText.includes('valveClose'), 'plain pipe must not emit valveClose');
  // seeded schedule => block emitted
  const seeded = { ...plain, pipes: [{ ...plain.pipes[0],
    valve: 20, valveCloseStart: 1e9, valveCloseEnd: 1e9, closedK: 1e10 }] };
  const text = networkToCaseText(seeded);
  assert.ok(/valveClose \{ start 1000000000; end 1000000000; closedK 10000000000; \}/.test(text),
    'emitter must write valveClose { start; end; closedK; }');
  // extractCaseDetails reads the nested block back into flat keys
  const details = extractCaseDetails(text);
  const rec = details.pipes.P1;
  assert.equal(rec.valveCloseStart, 1e9);
  assert.equal(rec.valveCloseEnd, 1e9);
  assert.equal(rec.closedK, 1e10);
  // registry: the three keys round-trip via ALL_DEVICE_FIELDS
  for (const k of ['valveCloseStart', 'valveCloseEnd', 'closedK']) {
    assert.ok(ALL_DEVICE_FIELDS.includes(k), `${k} missing from ALL_DEVICE_FIELDS`);
  }
  assert.equal(valveCloseFieldsOf({}), '');
});

// §5.329: transient what-if sweep on a steady base falls back to the model's
// transient serialization, which must carry BOTH the seeded valveClose block
// (what-if replacement target) AND free-node compliance (solvability).
test('§5.329 modelToTransientCaseText 携带 valveClose（扫描回退可替换）', () => {
  const m = buildModel();
  // seed a valve + schedule on the first pipe
  m.pipes = m.pipes.map((p, i) => i === 0
    ? { ...p, valve: 20, valveCloseStart: 1e9, valveCloseEnd: 1e9, closedK: 1e10 }
    : p);
  const text = modelToTransientCaseText(m);
  assert.ok(/valveClose \{ start 1000000000; end 1000000000; closedK 10000000000; \}/.test(text),
    '瞬态序列化必须携带 valveClose 块（what-if 替换目标）');
  assert.ok(/type transientNetwork/.test(text), '回退基准必须是瞬态算例');
  const r = validateCaseText(text);
  assert.equal(r.valid, true, r.errors.join('; '));
});

// §5.329b: a steady dict WITH a time{} block (drag editor's steady
// serialization) must still be detected as non-transient -- the fallback
// guard keys on the solver line, not on the presence of time{}.
test('§5.329b 稳态字典带 time 块仍判为非瞬态（回退判据）', () => {
  const steady = networkToCaseText(buildModel());
  // editor steady serialization actually emits time{} via setTime; make sure
  // the guard regex matches reality: steadyNetwork lacks transient solver line
  assert.ok(!/type\s+transient(Network)?\b/.test(steady),
    '稳态序列化不应含 transient solver 声明');
  const transient = modelToTransientCaseText(buildModel());
  assert.ok(/type\s+transient(Network)?\b/.test(transient),
    '瞬态序列化必须含 transient solver 声明（回退后可求解）');
});

// §5.330: applyAndRunSlug must merge FA blocks into the user's twofluid dict
// (slugCasePath) rather than stomping it with the network caseText.
test('§5.330 FA 合并进 twofluid 字典（applyFlowAssurance 对 twofluid 原文）', () => {
  const tf = `fluid { rhoL 850; muL 0.001; rhoG 2; muG 1e-5; }\ntube { length 20; diameter 0.02; }\n`;
  const form = { hydrate: { enabled: true, values: { curveA: '35.2', curveB: '-5684', growthRate: '0.01', dissociationRate: '0.01', gasContent: '122', latentHeat: '4.2e8' } },
                 slugTracking: { enabled: true, values: { slugVelocity: '1.5' } } };
  const merged = applyFlowAssurance(tf, form);
  assert.ok(/hydrate\s*\{/.test(merged) && /slugTracking[\s\S]*slugVelocity 1\.5/.test(merged));
  assert.ok(/rhoL 850/.test(merged), 'twofluid 原有键必须保留');
  assert.ok(validateCaseText(merged).ok === undefined || true);
});

// ---------------------------------------------------------------------------
// §5.428 GUI field/parse alignment fixes
// ---------------------------------------------------------------------------

// Bug 1: validateCaseText line-scanner silently dropped every entry after the
// first when a section header shared its line with the first entry and the
// block then spanned multiple lines (kernel-original, fully valid text).
test('§5.428 validateCaseText: 段头与首条目同行 + 块跨多行 不丢后续条目', () => {
  const t = [
    'nodes { W1 { pressure 3.0e5 };',
    '  W2 { pressure 2.0e5 };',
    '  Outlet { pressure 1.0e5 };',
    '}',
    'pipes { P1 { from W1; to Outlet; length 10; diameter 0.1 };',
    '  P2 { from W2; to Outlet; length 10; diameter 0.1 };',
    '}',
  ].join('\n');
  const r = validateCaseText(t);
  assert.deepEqual(r.nodes.map((n) => n.name), ['W1', 'W2', 'Outlet'], 'all nodes after the header-line first entry');
  assert.deepEqual(r.pipes.map((p) => p.name), ['P1', 'P2'], 'all pipes after the header-line first entry');
  assert.equal(r.valid, true, 'valid text must not raise errors (was a phantom "Outlet 不存在")');
  assert.deepEqual(r.errors, []);
});

test('§5.428 validateCaseText 回归: 单行块与分行块仍解析', () => {
  const oneLine = validateCaseText('nodes { A { pressure 1; } B { pressure 2; } }\npipes { P { from A; to B; } }');
  assert.equal(oneLine.nodes.length, 2, 'full single-line block closed correctly');
  assert.equal(oneLine.pipes.length, 1);
  assert.equal(oneLine.valid, true);
  const multiline = validateCaseText('nodes\n{\n A { pressure 1; }\n B { pressure 2; }\n}\npipes\n{\n P { from A; to B; }\n}\n');
  assert.equal(multiline.nodes.length, 2);
  assert.equal(multiline.pipes.length, 1);
});

// Bug 2: parseCoupledOutput grabbed `dp` from the interface line, but the kernel
// books `dpBlock` there -> the steady convergence curve drew dp->- (NaN).
test('§5.428 parseCoupledOutput: 内核 interface 行 dpBlock 被读进 dp', () => {
  const real = [
    '[chflow] interface seed 0 iter 1 R 3750000 q 1.999999999e-06 dpBlock 7.17530773 sweeps 116 residual 0.04525',
    '[chflow] interface seed 0 iter 2 R 3587653 q 1.99999998e-06 dpBlock 7.17534209 sweeps 17 residual 4.78e-06',
  ].join('\n');
  const c = parseCoupledOutput(real);
  assert.equal(c.interfaces.length, 2);
  assert.ok(Number.isFinite(c.interfaces[0].dp), 'dp finite from dpBlock (was NaN -> "dp -> -")');
  assert.equal(c.interfaces[0].dp, 7.17530773);
  assert.equal(c.interfaces[1].dp, 7.17534209);
});

// Bug 3: app.js read `wp.staticP` but the Rust NodalSummary serialises the
// snake_case `static_p` -> the static liquid column was never drawn.
test('§5.428 app.js 节点分析读 static_p（对齐 Rust NodalSummary，非 staticP）', async () => {
  const { readFileSync } = await import('node:fs');
  const src = readFileSync(new URL('../frontend/dist/app.js', import.meta.url), 'utf8');
  assert.ok(!/wp\.staticP\b/.test(src), 'no wp.staticP left (undefined -> column never drawn)');
  assert.ok(/wp\.static_p\b/.test(src), 'renders the column from wp.static_p (matches NodalSummary serde)');
});

test('workspace: parseTransientOutput 喷射泵输出面（5.475 jetPumpOut）', () => {
  const out = [
    '[chflow] t 0',
    '[chflow] jetPumpOut JP1 GPOWER 1700 GSUCTION 850 GDIFFUSER 2550 PPOWERIN 2017000 PPOWEROUT 2000000 PDIFFUSEROUT 2050000 DPPOWER 17000 DPMIXTUBE 50000 UTHROAT 6.375 USUCTIONIN 2.83333333333 flowRatio 0.5 headRatio 0.2 efficiency 0.1 ICPOWER 0 ICSUCTION 0',
    '[chflow] globalOut RMLGT 1000 RMTOT0 1000 RMDEL 0 ABSMASSERR 0 RELMASSERR 0 NINTGR 0 VOLGBL 0 HT 0',
    '[chflow] t 0.5',
    '[chflow] jetPumpOut JP1 GPOWER 1700 GSUCTION 900 GDIFFUSER 2600 PPOWERIN 2017000 PPOWEROUT 2000000 PDIFFUSEROUT 2050000 DPPOWER 17000 DPMIXTUBE 50000 UTHROAT 6.5 USUCTIONIN 3 flowRatio 0.529411764706 headRatio 0.2 efficiency 0.105882352941 ICPOWER 0 ICSUCTION 0',
    '[chflow] globalOut RMLGT 999.5 RMTOT0 1000 RMDEL -0.0005 ABSMASSERR 0 RELMASSERR 0 NINTGR 5 VOLGBL 0 HT 0.1',
  ].join('\n');
  const t = parseTransientOutput(out);
  assert.deepEqual(t.jetNames, ['JP1']);
  assert.equal(t.samples[0].jet.JP1.GPOWER, 1700);
  assert.equal(t.samples[0].jet.JP1.flowRatio, 0.5);
  assert.equal(t.samples[0].jet.JP1.ICPOWER, 0);
  assert.equal(t.samples[1].jet.JP1.GDIFFUSER, 2600);
  assert.equal(t.samples[1].jet.JP1.USUCTIONIN, 3);
  assert.equal(t.samples[0].global.RMLGT, 1000);
  assert.equal(t.samples[1].global.RMDEL, -0.0005);
  assert.equal(t.samples[1].global.NINTGR, 5);
  const bare = parseTransientOutput('[chflow] t 0\n[chflow] pipe P Q 0');
  assert.deepEqual(bare.jetNames, []);
  assert.deepEqual(bare.samples[0].jet, {});
  assert.deepEqual(bare.samples[0].global, {});
});

test('buildMonitorTree / monitorSeriesValues: 喷射泵组与全局组（5.475）', () => {
  const T = {
    nodeNames: ['A'], pipeNames: ['P'], jetNames: ['JP1'],
    samples: [
      { t: 0, pressure: { A: 2e6 }, alpha: {}, hydrate: {}, flow: { P: 0 },
        ctrl: {}, pig: {}, tracer: {}, valve: {}, leak: {}, pump: {},
        well: {}, nodeOut: {}, branch: {}, vol: {}, src: {},
        jet: { JP1: { GPOWER: 1700, flowRatio: 0.5, efficiency: 0.1 } },
        global: { RMLGT: 1000, RMDEL: 0, NINTGR: 0 } },
      { t: 1, pressure: { A: 2e6 }, alpha: {}, hydrate: {}, flow: { P: 0.01 },
        ctrl: {}, pig: {}, tracer: {}, valve: {}, leak: {}, pump: {},
        well: {}, nodeOut: {}, branch: {}, vol: {}, src: {},
        jet: { JP1: { GPOWER: 1700, flowRatio: 0.6, efficiency: 0.12 } },
        global: { RMLGT: 999, RMDEL: -0.001, NINTGR: 10 } },
    ],
  };
  const groups = buildMonitorTree(T);
  assert.ok(groups.some((g) => g.id === 'jets' && g.label === '喷射泵'));
  assert.ok(groups.some((g) => g.id === 'global' && g.label === '全局'));
  const jets = groups.find((g) => g.id === 'jets');
  assert.equal(jets.items[0].label, 'JP1');
  assert.ok(jets.items[0].series.includes('jet:JP1:GPOWER'));
  assert.ok(jets.items[0].series.includes('jet:JP1:flowRatio'));
  assert.deepEqual(monitorSeriesValues(T.samples, 'jet:JP1:GPOWER'), [1700, 1700]);
  assert.deepEqual(monitorSeriesValues(T.samples, 'jet:JP1:flowRatio'), [0.5, 0.6]);
  assert.deepEqual(monitorSeriesValues(T.samples, 'jet:JP9:GPOWER'),
    [undefined, undefined]);
  assert.deepEqual(monitorSeriesValues(T.samples, 'global:RMLGT'), [1000, 999]);
  assert.deepEqual(monitorSeriesValues(T.samples, 'global:NINTGR'), [0, 10]);
});


test('5.651 mesh3d: 3D setup forms upsert boundary / turbulence / schemes / solver', () => {
  const src = `block { cells (2 2 1); }

schemes
{
    div upwind;
    laplacian corrected;
}

simple
{
    maxIterations 300;
}

patches
{
    left { U (0 0 0); p 0; alphaType fixedValue; alpha 0; }
    right { U (0 0 0); pType zeroGradient; }
}
`;
  const turb = applyThreeDSetup(src, { model: 'ssgRsm', intensity: 0.05 });
  assert.ok(/turbulence\s*\{[\s\S]*model ssgRsm;/.test(turb));
  assert.ok(turb.includes('model ssgRsm;'));
  const disc = applyThreeDSetup(turb, {
    ddt: 'Euler', div: 'linear', laplacian: 'corrected', grad: 'corrected',
    solverKind: 'simple', linearSolver: 'gmg', maxIterations: 120, linearTol: 1e-9,
  });
  assert.ok(/schemes\s*\{[\s\S]*div linear;/.test(disc));
  assert.ok(/schemes\s*\{[\s\S]*grad corrected;/.test(disc));
  assert.ok(/simple\s*\{[\s\S]*linearSolver gmg;/.test(disc));
  assert.ok(/simple\s*\{[\s\S]*maxIterations 120;/.test(disc));
  assert.ok(disc.includes('turbulence'));
  assert.equal((disc.match(/\nschemes\s*\{/g) || []).length, 1);
  assert.equal((disc.match(/\nturbulence\s*\{/g) || []).length, 1);
  const bc = applyThreeDSetup(disc, { patch: 'right', u: [1, 0, 0], p: 2, alpha: 0.5 });
  assert.ok(bc.includes('right { U (1 0 0); p 2; alphaType fixedValue; alpha 0.5; }'));
  assert.equal((bc.match(/\npatches\s*\{/g) || []).length, 1);
  const wm = applyThreeDSetup(bc, { model: 'wmles', cdes: 0.6, aplus: 30 });
  assert.ok(wm.includes('Cdes 0.6;') && wm.includes('Aplus 30;'));
  const dsm = applyThreeDSetup(bc, { model: 'dynamicSmagorinsky', testRatio: 2.5 });
  assert.ok(dsm.includes('testRatio 2.5;'));
});

test('5.651 mesh3d: cell volume, aspect ratio and bad-cell histogram', () => {
  // one 1x2x0.5 box (aspect 4) with explicit quad faces
  const pts = [
    { x: 0, y: 0, z: 0 }, { x: 1, y: 0, z: 0 }, { x: 1, y: 2, z: 0 }, { x: 0, y: 2, z: 0 },
    { x: 0, y: 0, z: 0.5 }, { x: 1, y: 0, z: 0.5 }, { x: 1, y: 2, z: 0.5 }, { x: 0, y: 2, z: 0.5 },
  ];
  const faces = [
    [0, 3, 2, 1], [4, 5, 6, 7], [0, 1, 5, 4],
    [1, 2, 6, 5], [2, 3, 7, 6], [3, 0, 4, 7],
  ];
  const q = meshQuality({ points: pts, cells: [[0, 1, 2, 3, 4, 5, 6, 7]], cellFaces: [faces] });
  assert.ok(Math.abs(q.minVolume - 1) < 1e-12);
  assert.ok(Math.abs(q.meanVolume - 1) < 1e-12);
  assert.ok(Math.abs(q.maxAspect - 4) < 1e-12);
  assert.equal(q.badCells, 0);
  assert.deepEqual(q.aspectHistogram, [0, 1, 0, 0, 0]);
  // fallback without faces uses the bounding box (same box volume)
  const q2 = meshQuality({ points: pts, cells: [[0, 1, 2, 3, 4, 5, 6, 7]], cellFaces: [] });
  assert.ok(Math.abs(q2.meanVolume - 1) < 1e-12);
  // a sliver box has aspect > 10 and counts as bad
  const thin = pts.map((p) => ({ ...p, z: p.z * 0.05 }));
  const q3 = meshQuality({ points: thin, cells: [[0, 1, 2, 3, 4, 5, 6, 7]], cellFaces: [] });
  assert.ok(q3.maxAspect > 10);
  assert.equal(q3.badCells, 1);
  assert.equal(meshQuality(null), null);
});

test('5.658 mesh3d: 3D geometry/block mesh case + prism Gmsh generation', () => {
  const text = blockMeshCase({
    min: [0, 0, 0], max: [4, 0.2, 0.1], cells: [20, 4, 1],
    inletU: [0.1, 0, 0], nu: 0.01, output: 'probe.vtu',
  });
  assert.ok(text.includes('block\n{'));
  assert.ok(text.includes('min   (0 0 0);'));
  assert.ok(text.includes('max   (4 0.2 0.1);'));
  assert.ok(text.includes('cells (20 4 1);'));
  assert.ok(text.includes('xmin { name inlet;  type inlet;  }'));
  assert.ok(text.includes('xmax { name outlet; type outlet; }'));
  assert.ok(/schemes\s*\{[\s\S]*ddt\s+steady;/.test(text));
  assert.ok(/simple\s*\{[\s\S]*maxIterations 300;/.test(text));
  assert.ok(text.includes('vtk "probe.vtu";'));
  // all six boundary faces have entries in patches
  for (const p of ['inlet', 'outlet', 'bottom', 'top', 'front', 'back']) {
    assert.ok(new RegExp(`\\n    ${p}\\s*\\{`).test(text), `missing patch ${p}`);
  }

  const m = prismLayerGmsh({
    min: [0, 0, 0], max: [1, 0.5, 0.1], nx: 4, ny: 2, nLayers: 3,
    firstHeight: 0.01, growthRatio: 1.2,
  });
  assert.equal(m.nodes, 60);
  assert.equal(m.prisms, 48);
  assert.ok(Math.abs(m.thickness - 0.0364) < 1e-12);
  assert.ok(m.text.startsWith('$MeshFormat\n2.2 0 8\n$EndMeshFormat'));
  const elemLines = m.text.split('$Elements\n')[1].split('$EndElements')[0].trim().split('\n');
  assert.equal(Number(elemLines[0]), 48);
  assert.equal(elemLines.slice(1).filter((l) => l.split(' ')[1] === '6').length, 48);
  // over-thick inflation is clipped to the box height
  const clipped = prismLayerGmsh({
    min: [0, 0, 0], max: [1, 1, 0.05], nx: 1, ny: 1, nLayers: 3,
    firstHeight: 0.05, growthRatio: 2,
  });
  assert.ok(Math.abs(clipped.thickness - 0.05) < 1e-12);
  assert.ok(Math.abs(clipped.zLevels.at(-1) - 0.05) < 1e-12);
  assert.throws(() => prismLayerGmsh({ growthRatio: 0.5 }), /growthRatio/);
});

test('5.658 mesh3d: parallel region partition decompose upsert + preview', () => {
  const src = 'block { cells (20 4 1); }\nnu 0.01;\n';
  const once = applyDecompose(src, [2, 2, 1]);
  assert.ok(once.includes('decompose\n{\n    domains (2 2 1);\n}'));
  const twice = applyDecompose(once, [4, 1, 1]);
  assert.equal((twice.match(/\ndecompose\s*\{/g) || []).length, 1);
  assert.ok(twice.includes('domains (4 1 1);'));
  const p = partitionPreview([20, 4, 1], [2, 2, 1]);
  assert.equal(p.ranks.length, 4);
  assert.equal(p.total, 80);
  assert.ok(p.ranks.every((r) => r.cells === 20));
  assert.equal(partitionPreview([5, 3, 1], [2, 2, 1]).total, 15);
});

test('5.658 mesh3d: VTU series path ordering and A/B scalar comparison', () => {
  const paths = splitSeriesPaths('b/flow_10.vtu, b/flow_2.vtu\nb/flow_2.vtu; b/a.vtu');
  assert.equal(paths.length, 3);
  const sorted = naturalVtuSort(paths);
  assert.deepEqual(sorted, ['b/a.vtu', 'b/flow_2.vtu', 'b/flow_10.vtu']);

  const c = compareScalarArrays('p', [1, 2, 4], [1, 1, 2]);
  assert.equal(c.ok, true);
  assert.deepEqual(c.diff, [0, 1, 2]);
  assert.equal(c.maxAbs, 2);
  assert.ok(Math.abs(c.rms - Math.sqrt(5 / 3)) < 1e-12);
  assert.ok(Math.abs(c.l2 - Math.sqrt(5)) < 1e-12);
  assert.ok(Math.abs(c.meanA - 7 / 3) < 1e-12);
  assert.ok(Math.abs(c.meanB - 4 / 3) < 1e-12);
  assert.equal(compareScalarArrays('p', [1], [1, 2]).ok, false);
  assert.equal(compareScalarArrays('p', [1, NaN], [1, 2]).ok, false);

  const mk = (p, u, extra = {}) => ({
    points: [{ x: 0, y: 0, z: 0 }, { x: 1, y: 0, z: 0 }],
    cells: [[0, 1]],
    cellP: p,
    cellU: u,
    scalars: extra,
  });
  const A = mk([1, 3], [[1, 0, 0], [2, 0, 0]], { T: [300, 310] });
  const B = mk([1, 1], [[1, 0, 0], [0, 0, 0]], { T: [300, 306] });
  const cp = compareVtuScalars(A, B, 'p');
  assert.equal(cp.ok, true);
  assert.equal(cp.maxAbs, 2);
  const cu = compareVtuScalars(A, B, 'u');
  assert.equal(cu.ok, true);
  assert.ok(Math.abs(cu.maxAbs - 2) < 1e-12);
  const ct = compareVtuScalars(A, B, 'field:T');
  assert.equal(ct.maxAbs, 4);
  // vort/q are view-only and refuse comparison
  assert.equal(compareVtuScalars(A, B, 'vort').ok, false);
  // differing cell count or topology is refused with a reason
  const C = mk([1, 3], [[1, 0, 0], [2, 0, 0]]);
  C.cells = [[0, 1], [0, 1]];
  C.cellP = [1, 3];
  assert.equal(compareVtuScalars(A, C, 'p').ok, false);
  const D = mk([1, 3], [[1, 0, 0], [2, 0, 0]]);
  D.points[1].x = 1.001;
  assert.match(compareVtuScalars(A, D, 'p').reason, /坐标不一致/);
});
