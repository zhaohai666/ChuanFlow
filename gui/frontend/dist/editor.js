/**
 * Pure helpers for the drag-and-drop network editor. No DOM and no Tauri
 * imports here, so the layout / hit-test / serialization logic is shared by
 * the WebView canvas and by `node --test`.
 *
 * The model is intentionally small: nodes carry a canvas position plus the
 * fields the case needs; pipes reference node ids and carry geometry. Nothing
 * here mutates its input — every operation returns a new model.
 */

// §5.726 (MSCHEMA): the unified model schema is the single mapping from editor
// model fields to kernel dictionary destinations (flat pipe key vs nested
// block). The serializer consults it before writing any flat device key.
import { isFlatPipeField } from './modelSchema.js';

let uid = 0;
function nextId(prefix) {
  uid += 1;
  return `${prefix}${uid}`;
}

/** Create an empty editor model. */
export function emptyModel() {
  return {
    nodes: [], // { id, name, x, y, pressure: number|null }
    pipes: [], // { id, name, from, to, length, diameter, roughness, elevation }
    sources: [], // { name, node, rate }
    fluid: { rho: 850, mu: 0.1 }, // matches network.cpp defaults
    time: { dt: 0.01, endTime: 1, reportEvery: 1 },
    selection: null, // { kind: 'node'|'pipe', id }
    pendingLink: null, // node id awaiting a second click to complete a pipe
  };
}

function uniqueName(nodes, base) {
  const names = new Set(nodes.map((n) => n.name));
  if (!names.has(base)) return base;
  let i = 2;
  while (names.has(`${base}${i}`)) i += 1;
  return `${base}${i}`;
}

/** Add a node at (x, y). Returns { model, id }. */
export function addNode(model, x, y, name) {
  const id = nextId('n');
  const label = name || uniqueName(model.nodes, 'N');
  return {
    model: {
      ...model,
      nodes: [...model.nodes, { id, name: label, x, y, pressure: null }],
    },
    id,
  };
}

/** Move a node to (x, y); clamped to the canvas box. */
export function moveNode(model, id, x, y, width = 640, height = 420) {
  return {
    ...model,
    nodes: model.nodes.map((n) =>
      n.id === id
        ? {
            ...n,
            x: Math.max(12, Math.min(width - 12, x)),
            y: Math.max(12, Math.min(height - 12, y)),
          }
        : n,
    ),
  };
}

/** Remove a node and every pipe/source attached to it. */
export function removeNode(model, id) {
  const node = model.nodes.find((n) => n.id === id);
  if (!node) return model;
  return {
    ...model,
    nodes: model.nodes.filter((n) => n.id !== id),
    pipes: model.pipes.filter((p) => p.from !== node.name && p.to !== node.name),
    sources: model.sources.filter((s) => s.node !== node.name),
    selection: null,
    pendingLink: null,
  };
}

/** Set a node's fixed pressure; null makes it a free node. */
export function setNodePressure(model, id, pressure) {
  return {
    ...model,
    nodes: model.nodes.map((n) =>
      n.id === id
        ? { ...n, pressure: pressure === null || pressure === '' ? null : Number(pressure) }
        : n,
    ),
  };
}

/**
 * Connect two node ids with a pipe. Defaults match `network.cpp::loadNetwork`
 * so the generated case is runnable. Self-links and duplicates are ignored.
 */
export function addPipe(model, fromId, toId) {
  if (!fromId || !toId || fromId === toId) return model;
  const from = model.nodes.find((n) => n.id === fromId);
  const to = model.nodes.find((n) => n.id === toId);
  if (!from || !to) return model;
  if (model.pipes.some((p) => p.from === from.name && p.to === to.name)) return model;
  const id = nextId('p');
  const base = `P${model.pipes.length + 1}`;
  const name = uniqueName(model.pipes, base);
  return {
    ...model,
    pipes: [
      ...model.pipes,
      {
        id,
        name,
        from: from.name,
        to: to.name,
        length: 1000,
        diameter: 0.05,
        roughness: 0,
        elevation: 0,
      },
    ],
    pendingLink: null,
  };
}

/** Remove a pipe by id. */
export function removePipe(model, id) {
  return { ...model, pipes: model.pipes.filter((p) => p.id !== id), selection: null };
}

/** Add / remove a source attached to a node name. */
export function addSource(model, nodeName, rate = 1e-6) {
  if (!model.nodes.some((n) => n.name === nodeName)) return model;
  const name = uniqueName(model.sources, 'S');
  return { ...model, sources: [...model.sources, { name, node: nodeName, rate: Number(rate) }] };
}

export function removeSource(model, name) {
  return { ...model, sources: model.sources.filter((s) => s.name !== name) };
}

/** Update transient time controls (subset of fields). */
export function setTime(model, patch) {
  return { ...model, time: { ...model.time, ...patch } };
}

/** Update the fluid block (subset of fields: rho, mu). */
export function setFluid(model, patch) {
  const base = model.fluid || { rho: 850, mu: 0.1 };
  return { ...model, fluid: { ...base, ...patch } };
}

/** Edit one pipe's geometry fields (length/diameter/roughness/elevation). */
export function setPipeFields(model, pipeId, patch) {
  return {
    ...model,
    pipes: model.pipes.map((p) => (p.id === pipeId ? { ...p, ...patch } : p)),
  };
}

/** Edit a source's rate by its dictionary name. */
export function updateSourceRate(model, name, rate) {
  return {
    ...model,
    sources: model.sources.map((s) =>
      s.name === name ? { ...s, rate: Number(rate) } : s,
    ),
  };
}

/**
 * Canvas hit test: nearest node whose centre is within `radius`, else null.
 * Pure so it can be tested without a DOM.
 */
export function hitTestNode(model, x, y, radius = 14) {
  let best = null;
  let bestDist = radius * radius;
  for (const n of model.nodes) {
    const dx = n.x - x;
    const dy = n.y - y;
    const d2 = dx * dx + dy * dy;
    if (d2 <= bestDist) {
      bestDist = d2;
      best = n;
    }
  }
  return best;
}

/** Format a number compactly, mirroring the engine's 12-significant style. */
function fmt(v) {
  if (!Number.isFinite(Number(v))) return '0';
  return String(Number(v));
}

// ---------------------------------------------------------------------------
// Steady equipment field registry (P6-P8 fields + E4 families). One registry
// drives serialize, extractCaseDetails and the model rebuild so the three can
// never drift. Key names are the kernel's own (network.cpp pipe keys for
// ESP/lift/rod/compressor, pointElementsApp.cpp keys for the four standalone
// point elements, prefixed with the family tag to avoid cross-device clashes).
// ---------------------------------------------------------------------------
export const DEVICE_FIELDS = [
  // ESP advanced intake semantics (steady kernel reads both keys)
  'pumpGasFraction', 'pumpIntakePressure',
  // gas-lift valve (§5.89)
  'liftDomePressure', 'liftAreaRatio', 'liftSpringPressure',
  'liftDischargeCoeff', 'liftKappa',
  // rod pump (§5.90)
  'rodPlungerDiameter', 'rodStrokeLength', 'rodStrokesPerMinute', 'rodDiameter',
  'rodLength', 'rodYoungModulus', 'rodDensity',
  // E4: jet pump (§5.140)
  'jetNozzleArea', 'jetThroatArea', 'jetThroatLength', 'jetFrictionFactor',
  'jetMotiveRate', 'jetSuctionPressure', 'jetSuctionRate', 'jetDischargePressure',
  // E4: progressive cavity pump (§5.140)
  'pcpCavitiesPerRev', 'pcpCavityVolume', 'pcpRpm', 'pcpSlip',
  'pcpPressureRise', 'pcpDischargePressure', 'pcpIntakePressure',
  // E4: plunger gas lift (§5.140)
  'pglGasVolumePerCycle', 'pglReferencePressure', 'pglGasDensityAtReference',
  'pglCyclePeriod', 'pglOpenWindow', 'pglReleaseDepth',
  'pglCasingSurfacePressure', 'pglTubingSurfacePressure', 'pglLiquidDensity',
  'pglDomePressure', 'pglAreaRatio', 'pglSpringPressure', 'pglPortDiameter',
  'pglDischargeCoeff', 'pglKappa',
  // E4: separator (§5.115 / pointElementsApp.cpp)
  'sepFeedRate', 'sepPressure', 'sepTemperature', 'sepEfficiency', 'sepDP',
  'sepGasGravity', 'sepOilDensity', 'sepGor', 'sepWaterCut',
  // E4: compressor — real network.cpp pipe keys (§5.156), no prefix needed
  'pressureRatio', 'shutoffRatio', 'ratedRate', 'polytropicEfficiency',
  'kappa', 'specificGasConstant', 'compressibility',
  // §5.281 点元油嘴族（chokes / apiChokes / twoPhaseChokes，GUI 平铺键，
  // 顶层块用内核键名，见 deviceBlocksFromModel）
  'chokePhase', 'chokeArea', 'chokeCd', 'chokePUp', 'chokePDn',
  'chokeRho', 'chokeKappa', 'chokeVaporP',
  'apiChokeTheory', 'apiChokeGas', 'apiChokeDiameter', 'apiChokePUp',
  'apiChokePDn', 'apiChokeTUp', 'apiChokeGg', 'apiChokeZ', 'apiChokeKappa',
  'apiChokeRho', 'apiChokeCd',
  'tpChokeTheory', 'tpChokePUp', 'tpChokeDiameter', 'tpChokeGlr',
  // §5.281 batch18 多相泵图（multiphasePumpMaps）的工况标量；变长列表键
  // 见 PUMP_MAP_LIST_FIELDS（只进顶层块，不进管条目）。
  'mpOperatingGvf', 'mpOperatingFn',
];

/**
 * §5.281 词键映射：GUI 模型存数值枚举（属性面板是纯数字格），内核
 * `chokes{}`/`apiChokes{}`/`twoPhaseChokes{}` 读词（getWordOr）。索引即枚举值。
 */
export const CHOKE_PHASE_WORDS = ['liquid', 'gas'];
export const API_CHOKE_THEORY_WORDS = ['api14b', 'api11v2'];
export const TWO_PHASE_CHOKE_THEORY_WORDS = [
  'gilbert', 'ros', 'baxendell', 'achong', 'pilehvari',
];
/** 词 → 枚举（块回填用）；未知词回落 0（内核缺省同位）。 */
export const WORD_TO_CHOKE_PHASE = { liquid: 0, gas: 1 };
export const WORD_TO_API_CHOKE_THEORY = { api14b: 0, api11v2: 1 };
export const WORD_TO_TWO_PHASE_CHOKE_THEORY = {
  gilbert: 0, ros: 1, baxendell: 2, achong: 3, pilehvari: 4,
};

/**
 * 多相泵图的变长列表键（gvfGrid/fnGrid/flow/dp/power）。GUI 模型里存
 * 空格/逗号分隔的字符串（属性面板走文本输入），序列化进顶层块时解析成
 * 内核 `getScalarList` 需要的 `( ... )` 列表；回填时重新归一为同一串，
 * 保证 model→text→model 稳定。这些键【不】进 DEVICE_FIELDS（管条目里不
 * 平铺列表），但进 ALL_DEVICE_FIELDS（回读表）。
 */
export const PUMP_MAP_LIST_FIELDS = [
  'mpGvfGrid', 'mpFnGrid', 'mpFlow', 'mpDp', 'mpPower',
];
/** GUI 列表键 → 内核块键名。 */
export const PUMP_MAP_LIST_KERNEL_KEYS = {
  mpGvfGrid: 'gvfGrid', mpFnGrid: 'fnGrid', mpFlow: 'flow',
  mpDp: 'dp', mpPower: 'power',
};

/** '0, 0.5 1' → '0 0.5 1'（fmt 归一，空/非法输入 → ''）。 */
export function normalizeNumList(v) {
  if (Array.isArray(v)) v = v.join(' ');
  const toks = String(v ?? '').replace(/[()]/g, '').split(/[\s,]+/).filter(Boolean);
  const nums = toks.map(Number);
  if (nums.some((n) => !Number.isFinite(n))) return '';
  return nums.map(fmt).join(' ');
}

/**
 * P0 (§5.246) control-valve family: three keys the steady kernel has read
 * since the P0 increment but the canvas never declared.
 *
 *   fcv          — flow-control valve holding this rate (m3/s, signed
 *                  from -> to); the edge's dP becomes an OUTPUT.
 *   blockValve   — shut block valve, rate exactly 0 (1 = shut).
 *   checkValve   — one-way edge, open while p(from) >= p(to).
 *
 * Kernel guards these three share (network.cpp:4970-4985): a valve states
 * its duty as a RATE, so it may only ride a plain circular bore — annulus,
 * duct, QMOM, separator, PCP and jet-pump edges are refused, and `fcv`
 * together with `blockValve` is refused because a valve either holds a rate
 * or is shut. `valveK` (the `valve` key) is a different family: it prices a
 * loss coefficient, not a duty, so it composes with all three.
 */
export const VALVE_FIELDS = ['fcv', 'blockValve', 'checkValve'];

/** Which model field name carries each valve flag (0/absent = not declared). */
export const VALVE_SWITCHES = {
  fcv: 'fcv',
  blockValve: 'blockValve',
  checkValve: 'checkValve',
};

/**
 * §5.328 transient valve-schedule block (§5.89 steady `valve K` 的瞬态同伴):
 * `valveClose { start; end; closedK; }` rides the pipe entry and is what the
 * transient what-if sweep (关阀开始/关阀结束/关闭阻力) replaces. Flat model
 * keys, emitted as one nested block only when all three are > 0 — a plain
 * pipe keeps byte identity (same rule as every other emitter here). Defaults
 * start=end=1e9 (effectively never closes within a run) so "加阀门" can seed
 * the block without changing steady behaviour.
 */
export const VALVE_CLOSE_FIELDS = ['valveCloseStart', 'valveCloseEnd', 'closedK'];

export function valveCloseFieldsOf(p = {}) {
  const s = Number(p.valveCloseStart), e = Number(p.valveCloseEnd), k = Number(p.closedK);
  if (!(s > 0) || !(e > 0) || !(k > 0)) return '';
  return ` valveClose { start ${fmt(s)}; end ${fmt(e)}; closedK ${fmt(k)}; }`;
}


/** Base (M5) pipe keys that also carry equipment but predate the registry. */
export const BASIC_DEVICE_FIELDS = [
  'valve', 'pumpHead', 'pumpRate', 'pumpShutoffHead', 'pumpStages', 'pumpSpeed',
  ...VALVE_FIELDS, ...VALVE_CLOSE_FIELDS,
];

/**
 * Kernel guard mirror for the valve family — returns an error string or null.
 * Kept as a pure function so the property panel and the writer share one
 * truth: `validateCaseText` is the last line of defence, not the only one.
 */
export function valveFamilyError(p = {}) {
  const fcv = Number(p.fcv);
  const hasFcv = Number.isFinite(fcv) && fcv !== 0;
  const block = Number(p.blockValve) > 0;
  if (hasFcv && block) {
    return 'fcv 与 blockValve 不能同时声明（内核：一个阀要么持流量、要么关断）';
  }
  if ((hasFcv || block || Number(p.checkValve) > 0)
    && (Number(p.annulusInner) > 0 || Number(p.ductHeight) > 0
      || Number(p.qmomBeta) > 0 || Number(p.sepFeedRate) > 0
      || Number(p.pcpCavityVolume) > 0 || Number(p.jetNozzleArea) > 0)) {
    return '阀门族只能挂在普通圆管上（内核拒绝环空/矩形管/QMOM/分离器/螺杆泵/射流泵边）';
  }
  return null;
}

/**
 * Pipe THERMAL keys (steady temperature march, kernel §5.144 / §5.188).
 *
 * These are NOT a device: nothing geometric changes and no row is added. They
 * are pipe properties that switch on the passive temperature march the
 * hydraulic solution already ran beside (5.144) and, since 5.194, can feed
 * back into rho/mu when the fluid is compositional.
 *
 * Kernel grammar this mirrors (network.cpp:4231-4371):
 *
 *   jouleThomson <K/Pa>            signed; positive = cooling on expansion
 *   jouleThomson eos|eosSrk        coefficient from the fluid's own EOS
 *   wallHeatTransfer <W/(m K)>     overall U per unit length, one number
 *   wallHeatTransferSegments {24}  ...or one entry per march segment
 *   wallModel constant|geothermal  0 = one wall temperature, 1 = profile
 *   wallTemperature <K>            constant model only
 *   surfaceTemperature <K>         geothermal anchor (at the INLET datum)
 *   geothermalGradient <K/m>       geothermal slope
 *   heatCapacity <J/(kg K)>        stream c_p, the wall term needs it
 *   insulation { innerRadius; thickness {...}; conductivity {...};
 *                outerCoefficient }   the layered stack (5.188)
 *
 * Refusals the kernel raises that we reproduce on the client side, so the
 * property panel cannot build a case the solver will reject:
 *   - insulation AND a declared wallHeatTransfer (=U priced twice)
 *   - a single wallHeatTransfer AND wallHeatTransferSegments (one way only)
 *   - wallHeatTransferSegments that is not exactly 24 long
 *   - wall keys with no wall exchange at all (pure-JT march reads none)
 *   - wallModel constant + geothermal keys, and the reverse
 *   - thermal keys on a pipe with no marched fluid (no blackoil / pvt)
 *   - negative U, negative segment U, negative temperatures
 */
export const THERMAL_FIELDS = [
  'jouleThomson', 'wallHeatTransfer', 'wallModel', 'wallTemperature',
  'surfaceTemperature', 'geothermalGradient', 'heatCapacity',
];

/**
 * The pass-through keys of the layered stack (`insulation{}`). Kept flat in
 * the editor model as `insulInnerRadius` / `insulThickness` / ... because the
 * canvas property grid is a flat number list; the writer rebuilds the nested
 * dictionary. `null` thickness/conductivity = layer list absent.
 */
export const INSULATION_FIELDS = [
  'insulInnerRadius', 'insulThickness', 'insulConductivity', 'insulOuterFilm',
];

/**
 * Increments 5/6/7: the controller / leak /
 * tracer families. `controllerType` codes OLGA's controller kinds (1 = PID);
 * `leakOn` is the declared-but-inert flag (0 = absent, like every other
 * switch) while `leakDiameter` is the positive trigger; `tracerInjection`
 * carries the tracer NAME (string), empty = not declared.
 */
export const CONTROLLER_FIELDS = [
  'controllerType', 'controllerKp', 'controllerKi', 'controllerKd',
  'controllerSetpoint', 'controllerMode',
  // OLGA 语义升级：控制器族的 10 个扩展键（内核 `controllers{}` 新 grammar）。
  // 数值键在 GUI 模型里存数字，`controllerOpenMode` 存字符串 'above' | 'below'。
  'controllerBias', 'controllerMinSignal', 'controllerMaxSignal',
  'controllerMaxChange', 'controllerOpeningTime', 'controllerClosingTime',
  'controllerManualOutput', 'controllerOpenMode', 'controllerDelay',
  'controllerReset',
  // Increment 5b：信号族五员的键（内核 `controllers{}` 新 grammar）。
  'controllerSecondary', 'controllerMinSetpoint', 'controllerMaxSetpoint',
  'controllerHighFrom', 'controllerLowFrom',
  'controllerInitialController', 'controllerLowLimit', 'controllerHighLimit',
  'controllerFunction', 'controllerInput', 'controllerMeasure',
  // Increment 5c: PMCAS moving-average window (integer samples, 0 = inert).
  'controllerPmcasWindow',
  // Increment 5c: 末六员(override/asc/manual/table/std/linearcombination)的键。
  'controllerSelectionMode', 'controllerAmp1', 'controllerAmp2',
  'controllerNormRange', 'controllerRangeCheck', 'controllerTableX',
  'controllerTableY', 'controllerRhoSurface', 'controllerOutputUnit',
  'controllerCoefficients',
];
/** 控制器族里以字符串回读的键（同 tracer 的名字键，不许走 Number 转换）。 */
export const CONTROLLER_STRING_FIELDS = [
  'controllerOpenMode', 'controllerSecondary', 'controllerHighFrom',
  'controllerLowFrom', 'controllerFunction', 'controllerInput',
  'controllerInitialController', 'controllerMeasure',
  'controllerSelectionMode', 'controllerRangeCheck', 'controllerOutputUnit',
];
/** 扩展键的内核缺省：序列化时等于缺省即静默，回读缺省必须与此一致。 */
export const CONTROLLER_DEFAULTS = {
  controllerBias: 0, controllerMinSignal: 0, controllerMaxSignal: 1,
  controllerMaxChange: 0.2, controllerOpeningTime: 10, controllerClosingTime: 10,
  controllerManualOutput: 0, controllerOpenMode: 'above', controllerDelay: 0,
  controllerReset: 0,
  controllerSecondary: '', controllerMinSetpoint: 0, controllerMaxSetpoint: 0,
  controllerHighFrom: '', controllerLowFrom: '',
  controllerInitialController: 'high', controllerLowLimit: 0,
  controllerHighLimit: 0, controllerFunction: '', controllerInput: '',
  controllerMeasure: 'pressure', controllerPmcasWindow: 0,
  controllerSelectionMode: 'low', controllerAmp1: 0, controllerAmp2: 0,
  controllerNormRange: 0, controllerRangeCheck: 'off',
  controllerTableX: [], controllerTableY: [], controllerRhoSurface: 0,
  controllerOutputUnit: 'Sm3/s', controllerCoefficients: [],
};
export const LEAK_FIELDS = ['leakOn', 'leakDiameter', 'leakDischargeCoeff'];
export const TRACER_FIELDS = ['tracerInjection'];

// The kernel grammar (network.cpp / transient.cpp `controllers{}`) names the
// type as a WORD, not a number; the GUI model keeps the numeric enum so the
// glyph/panel switches stay numeric. This pair is the single mapping.
// Increment 5b: the remaining five (CascadeController / SelectorController /
// ScalerController / SwitchController / AlgebraicController keyinfo sections).
export const CONTROLLER_TYPE_WORDS = {
  1: 'pid', 2: 'esd', 3: 'psv',
  4: 'cascade', 5: 'selector', 6: 'scaler', 7: 'switch', 8: 'algebraic',
  9: 'override', 10: 'asc', 11: 'manual', 12: 'table', 13: 'std',
  14: 'linearcombination',
};
export const CONTROLLER_WORD_TYPES = {
  pid: 1, esd: 2, psv: 3,
  cascade: 4, selector: 5, scaler: 6, switch: 7, algebraic: 8,
  override: 9, asc: 10, manual: 11, table: 12, std: 13, linearcombination: 14,
};

/** March segments a per-segment U list must match (kernel constant). */
export const THERMAL_SEGMENTS = 24;

/** wallModel codes (kernel: 0 constant, 1 geothermal). */
export const WALL_MODEL = { constant: 0, geothermal: 1 };

/**
 * Is any thermal key declared on this pipe? Mirrors `Pipe::thermalOn()`'s
 * trigger set plus the "declared but inert" keys, which the kernel refuses
 * rather than ignores — so they must count as declared here too.
 */
export function thermalDeclared(p = {}) {
  for (const k of THERMAL_FIELDS) if (Number(p[k])) return true;
  if (Number(p.jouleThomson)) return true;
  if (p.jouleThomsonEos) return true;
  if (insulationDeclared(p)) return true;
  if (Array.isArray(p.wallHeatTransferSegments)
    && p.wallHeatTransferSegments.length) return true;
  return false;
}

/** Does this pipe declare the layered stack? */
export function insulationDeclared(p = {}) {
  return Number(p.insulInnerRadius) > 0
    && Array.isArray(p.insulThickness) && p.insulThickness.length > 0;
}

/**
 * Kernel guard mirror for the thermal keys — returns an error string or null.
 * The pipe's fluid context is passed in because one refusal (thermal keys on a
 * constant-property network) depends on it, not on the pipe.
 *
 * `fluid` is the case-level fluid record: `{ marched: bool }` where marched
 * means the case carries a blackoil or pvt block (the only two marches that
 * can carry a temperature).
 */
export function thermalError(p = {}, fluid = { marched: true }) {
  if (!thermalDeclared(p)) return null;

  const U = Number(p.wallHeatTransfer) || 0;
  const segs = Array.isArray(p.wallHeatTransferSegments)
    ? p.wallHeatTransferSegments.map(Number) : [];
  const insul = insulationDeclared(p);
  const model = Number(p.wallModel) || 0;

  if (fluid.marched === false) {
    return '热学键需要可输运温度的流体（blackoil 或 pvt）：定物性网络没有温度可携';
  }
  if (U < 0) {
    return 'wallHeatTransfer 为负：单位长度总传热系数是折合后的正值';
  }
  if (segs.some((u) => u < 0)) {
    return 'wallHeatTransferSegments 含负值：分段系数是正值或 0（绝热）';
  }
  if (insul && (U > 0 || segs.length)) {
    return 'insulation 与 wallHeatTransfer 不能同声明：层叠结构已经把 U 算出来了';
  }
  if (U > 0 && segs.length) {
    return 'wallHeatTransfer 与 wallHeatTransferSegments 不能同声明：只能择一给壁面定价';
  }
  if (segs.length && segs.length !== THERMAL_SEGMENTS) {
    return `wallHeatTransferSegments 需要恰好 ${THERMAL_SEGMENTS} 个分段值（当前 ${segs.length}）`;
  }
  if (insul) {
    const th = p.insulThickness.map(Number);
    const kd = p.insulConductivity.map(Number);
    if (th.length !== kd.length) {
      return `insulation 每层厚度要配一个导热系数（thickness ${th.length} / conductivity ${kd.length}）`;
    }
    if (th.some((d) => !(d > 0))) {
      return 'insulation 层厚必须为正：零厚度壳不是一层';
    }
    if (kd.some((k) => !(k > 0))) {
      return 'insulation 导热系数必须为正';
    }
    if (Number(p.insulOuterFilm) < 0) {
      return 'insulation 外膜系数为负：外膜是正数或省略';
    }
  }

  // The EOS Joule-Thomson coefficient is R T^2/(p c_p) dZ/dT, so it cannot be
  // priced without the stream's c_p — refuse it before the wall-key sweep
  // below, which would otherwise swallow a bare `jouleThomson eos` case.
  if (p.jouleThomsonEos && !(Number(p.heatCapacity) > 0)) {
    return 'jouleThomson eos 需要正的 heatCapacity：EOS 焦汤系数是 R T^2/(p c_p) dZ/dT';
  }

  // Is there any PRICED exchange at all? A pure Joule-Thomson march reads no
  // wall key, so the kernel refuses them rather than ignoring them.
  const hasExchange = U > 0 || segs.some((u) => u > 0) || insul;
  const wallKeys = ['wallModel', 'wallTemperature', 'surfaceTemperature',
    'geothermalGradient'].filter((k) => Number(p[k]));
  if (!hasExchange) {
    // heatCapacity alone is fine on the EOS path (already validated above);
    // on a constant-JT path a bare c_p is read by nothing.
    const inertCp = Number(p.heatCapacity) > 0 && !p.jouleThomsonEos;
    if (wallKeys.length || inertCp) {
      return '没有任何壁面交换却声明了壁面/热容键：纯焦汤马赫推进不读它们';
    }
    return null;
  }

  if (model === WALL_MODEL.constant) {
    if (!Number(p.wallTemperature)) {
      return '定壁温模型需要 wallTemperature';
    }
    if (Number(p.surfaceTemperature) || Number(p.geothermalGradient)) {
      return 'wallModel constant 下不能声明地温键：壁面是一个温度';
    }
  } else if (model === WALL_MODEL.geothermal) {
    if (!Number(p.surfaceTemperature)) {
      return '地温模型需要 surfaceTemperature：剖面锚在入口基准';
    }
    if (Number(p.wallTemperature)) {
      return 'wallModel geothermal 下不能声明 wallTemperature：壁温来自剖面';
    }
  } else {
    return `wallModel 只能是 ${WALL_MODEL.constant}(constant) 或 ${WALL_MODEL.geothermal}(geothermal)`;
  }

  if (Number(p.wallTemperature) < 0 || Number(p.surfaceTemperature) < 0
    || Number(p.geothermalGradient) < 0 || Number(p.heatCapacity) < 0) {
    return '热学状态为负：温度是开尔文，梯度是 K/m，c_p 是 J/(kg K)';
  }
  return null;
}

/**
 * Every key the GUI can round-trip through a case dictionary: equipment plus
 * the thermal pipe properties.
 *
 * Thermal keys are listed here on purpose. `extractCaseDetails` iterates this
 * array to pull a pipe record back and the writer iterates it to emit, so one
 * array means one truth — a key that is readable but not writable (or the
 * reverse) is exactly the drift this registry exists to prevent.
 */
export const ALL_DEVICE_FIELDS = [
  ...BASIC_DEVICE_FIELDS, ...DEVICE_FIELDS, ...THERMAL_FIELDS,
  ...INSULATION_FIELDS, ...CONTROLLER_FIELDS, ...LEAK_FIELDS, ...TRACER_FIELDS,
  ...PUMP_MAP_LIST_FIELDS,
];

/**
 * E4 device families: `switch` is the > 0 trigger, `fields` the editable
 * properties, `block` the top-level point-element dictionary block consumed
 * by `chflow-1d-point-elements` (null for compressor, whose keys are native
 * network.cpp pipe keys solved by `chflow-1d-steady`).
 */
export const DEVICE_FAMILIES = [
  {
    id: 'jetPump', label: '射流泵', switch: 'jetNozzleArea', block: 'jetPumps',
    fields: ['jetNozzleArea', 'jetThroatArea', 'jetThroatLength', 'jetFrictionFactor',
      'jetMotiveRate', 'jetSuctionPressure', 'jetSuctionRate', 'jetDischargePressure'],
    defaults: {
      jetNozzleArea: 1e-4, jetThroatArea: 4e-4, jetThroatLength: 0.2,
      jetFrictionFactor: 0.02, jetMotiveRate: 2e-3, jetSuctionPressure: 2e6,
      jetSuctionRate: 0, jetDischargePressure: 2.05e6,
    },
  },
  {
    id: 'pcp', label: '螺杆泵 PCP', switch: 'pcpCavityVolume', block: 'pcpPumps',
    fields: ['pcpCavitiesPerRev', 'pcpCavityVolume', 'pcpRpm', 'pcpSlip',
      'pcpPressureRise', 'pcpDischargePressure', 'pcpIntakePressure'],
    defaults: {
      pcpCavitiesPerRev: 2, pcpCavityVolume: 1.2e-5, pcpRpm: 120, pcpSlip: 2e-12,
      pcpPressureRise: 8e6, pcpDischargePressure: 0, pcpIntakePressure: 0,
    },
  },
  {
    id: 'plungerGasLift', label: '柱塞气举', switch: 'pglGasVolumePerCycle',
    block: 'plungerGasLifts',
    fields: ['pglGasVolumePerCycle', 'pglReferencePressure',
      'pglGasDensityAtReference', 'pglCyclePeriod', 'pglOpenWindow',
      'pglReleaseDepth', 'pglCasingSurfacePressure', 'pglTubingSurfacePressure',
      'pglLiquidDensity', 'pglDomePressure', 'pglAreaRatio', 'pglSpringPressure',
      'pglPortDiameter', 'pglDischargeCoeff', 'pglKappa'],
    defaults: {
      pglGasVolumePerCycle: 0.5, pglReferencePressure: 1e5,
      pglGasDensityAtReference: 1.2, pglCyclePeriod: 600, pglOpenWindow: 30,
      pglReleaseDepth: 1500, pglCasingSurfacePressure: 8e6,
      pglTubingSurfacePressure: 4e6, pglLiquidDensity: 900, pglDomePressure: 9e6,
      pglAreaRatio: 0.1, pglSpringPressure: 0, pglPortDiameter: 0.01,
      pglDischargeCoeff: 0.665, pglKappa: 1.3,
    },
  },
  {
    id: 'separator', label: '分离器', switch: 'sepFeedRate', block: 'separators',
    fields: ['sepFeedRate', 'sepPressure', 'sepTemperature', 'sepEfficiency',
      'sepDP', 'sepGasGravity', 'sepOilDensity', 'sepGor', 'sepWaterCut'],
    defaults: {
      sepFeedRate: 0.01, sepPressure: 2e6, sepTemperature: 340, sepEfficiency: 1,
      sepDP: 0, sepGasGravity: 0.75, sepOilDensity: 850, sepGor: 180,
      sepWaterCut: 0.05,
    },
  },
  {
    id: 'compressor', label: '压缩机', switch: 'pressureRatio', block: null,
    fields: ['pressureRatio', 'shutoffRatio', 'ratedRate',
      'polytropicEfficiency', 'kappa', 'specificGasConstant', 'compressibility'],
    defaults: {
      pressureRatio: 2, shutoffRatio: 2.4, ratedRate: 0.05,
      polytropicEfficiency: 0.9, kappa: 1.3, specificGasConstant: 518.28,
      compressibility: 0.95,
    },
  },
  // ---- §5.281 点元油嘴族（chflow-1d-point-elements 闭式解）----------------
  // 单/两相油嘴走内核 `chokes{}` 段：气相是等熵喷嘴（kappa>1），液相是
  // Bernoulli 直到闪蒸（vaporPressure）。默认值即 tests/cases/steadyChokes
  // 的 CK_LIQ 锚点（m = 5.1 kg/s），加完即可跑。
  {
    id: 'choke', label: '油嘴', switch: 'chokeArea', block: 'chokes',
    fields: ['chokePhase', 'chokeArea', 'chokeCd', 'chokePUp', 'chokePDn',
      'chokeRho', 'chokeKappa', 'chokeVaporP'],
    defaults: {
      chokePhase: 0, chokeArea: 1e-4, chokeCd: 0.85, chokePUp: 5e6,
      chokePDn: 3e6, chokeRho: 900, chokeKappa: 0, chokeVaporP: 1e5,
    },
  },
  // API 14B / API 11V2 油嘴（字段单位制内核自转，SI 进）。Cd=0 → 内核缺省
  // （0.90/0.85/0.67 按理论/相态）。默认取液相臂（rho 必填）。
  {
    id: 'apiChoke', label: 'API 油嘴', switch: 'apiChokeDiameter',
    block: 'apiChokes',
    fields: ['apiChokeTheory', 'apiChokeGas', 'apiChokeDiameter', 'apiChokePUp',
      'apiChokePDn', 'apiChokeTUp', 'apiChokeGg', 'apiChokeZ', 'apiChokeKappa',
      'apiChokeRho', 'apiChokeCd'],
    defaults: {
      apiChokeTheory: 0, apiChokeGas: 0, apiChokeDiameter: 0.00635,
      apiChokePUp: 5e6, apiChokePDn: 2e6, apiChokeTUp: 310, apiChokeGg: 0.75,
      apiChokeZ: 1, apiChokeKappa: 1.3, apiChokeRho: 850, apiChokeCd: 0.85,
    },
  },
  // 两相临界流嘴：q_L = p_up s^n / (C GLR^m)（Gilbert 族，5 个理论词）。
  {
    id: 'twoPhaseChoke', label: '两相油嘴', switch: 'tpChokeDiameter',
    block: 'twoPhaseChokes',
    fields: ['tpChokeTheory', 'tpChokePUp', 'tpChokeDiameter', 'tpChokeGlr'],
    defaults: {
      tpChokeTheory: 0, tpChokePUp: 1e7, tpChokeDiameter: 0.00635,
      tpChokeGlr: 150,
    },
  },
  // Framo 多相泵图（GVF x FN 双线性表）。5 个变长列表走字符串键（属性面板
  // 文本输入），operatingGvf 是 >0 开关（0 = 未声明，GUI 语义）。
  {
    id: 'multiphasePumpMap', label: '多相泵图', switch: 'mpOperatingGvf',
    block: 'multiphasePumpMaps',
    fields: ['mpGvfGrid', 'mpFnGrid', 'mpFlow', 'mpDp', 'mpPower',
      'mpOperatingGvf', 'mpOperatingFn'],
    defaults: {
      mpGvfGrid: '0 0.5 1', mpFnGrid: '4000 6000',
      mpFlow: '0.015 0.025 0.01 0.018 0.002 0.004',
      mpDp: '300000 500000 150000 300000 0 0',
      // power is the shaft input: each corner must exceed q*dp (hydraulic),
      // otherwise the bilinear map reports efficiency > 1 (old table gave 1.2)
      mpPower: '5200 14400 1750 6200 80 120',
      mpOperatingGvf: 0.5, mpOperatingFn: 6000,
    },
  },
  // ---- P0 valve family (§5.246, OLGA 的 FCV / SHUTIN / checkvalve) -------
  // These three solve their rate in the assembly rather than marching a
  // gradient, which is why they live beside the machines: the row's unknown
  // set changes, not just its friction.
  {
    id: 'fcv', label: '流量控制阀 FCV', switch: 'fcv', block: null,
    fields: ['fcv'],
    defaults: { fcv: 0.01 },
  },
  {
    id: 'blockValve', label: '关断阀', switch: 'blockValve', block: null,
    fields: ['blockValve'],
    defaults: { blockValve: 1 },
  },
  {
    id: 'checkValve', label: '单向阀', switch: 'checkValve', block: null,
    fields: ['checkValve'],
    defaults: { checkValve: 1 },
  },
  // ---- Thermal pipe property (§5.144 / §5.188, not a device) -------------
  // Listed here so the canvas toolbar, the property panel, the removal action
  // and the glyph painter iterate one list. Nothing geometric changes and no
  // row is added: these keys switch on the passive temperature march the
  // hydraulic solution already ran beside. The switch is wallHeatTransfer
  // because a positive U is the only declaration that prices an exchange —
  // a bare jouleThomson is a readout with no wall to relax toward.
  {
    id: 'thermal', label: '管壁传热', switch: 'wallHeatTransfer',
    block: null, kind: 'property',
    fields: [...THERMAL_FIELDS, ...INSULATION_FIELDS],
    defaults: {
      jouleThomson: 2e-6, wallHeatTransfer: 12, wallModel: WALL_MODEL.constant,
      wallTemperature: 278.15, surfaceTemperature: 0, geothermalGradient: 0,
      heatCapacity: 2100,
      insulInnerRadius: 0, insulThickness: null, insulConductivity: null,
      insulOuterFilm: 0,
    },
  },
  // ---- Increments 5/6/7: controller / leak / tracer (OLGA §5.246 控制族) --
  // The controller rides a pipe like the P0 valves: it declares a duty, not a
  // geometry. `controllerType` is the switch (1 = PID, OLGA's PIDController);
  // `controllerMode` defaults to the kernel's own default 1 = Auto.
  {
    id: 'controller', label: 'PID 控制器', switch: 'controllerType', block: null,
    fields: [...CONTROLLER_FIELDS],
    defaults: {
      controllerType: 1, controllerKp: 1, controllerKi: 0.1, controllerKd: 0,
      controllerSetpoint: 0, controllerMode: 1,
      // 内核缺省值：全部等于缺省 => 序列化静默 => 回读缺省 => 再序列化恒等。
      ...CONTROLLER_DEFAULTS,
    },
  },
  // Leak: `leakOn` is the switch (the kernel refuses a bore declared with
  // `on 0`); the bore and Cd are priced together with it.
  {
    id: 'leak', label: '泄漏点', switch: 'leakOn', block: null,
    fields: [...LEAK_FIELDS],
    defaults: { leakOn: 1, leakDiameter: 0.01, leakDischargeCoeff: 0.665 },
  },
  // Tracer: like thermal, a pipe PROPERTY rather than a point element — the
  // switch is a string (tracer name), empty = not declared, so it keeps the
  // `kind: 'property'` exemption from the numeric round-trip contract.
  {
    id: 'tracer', label: '示踪剂注入', switch: 'tracerInjection',
    block: null, kind: 'property',
    fields: [...TRACER_FIELDS],
    defaults: { tracerInjection: '' },
  },
];

/**
 * The five E4 families (excludes the three P6-P8 devices already wired in).
 * Exported so the toolbar, property panel, removal action and block emitter
 * all iterate the same list.
 */
export const E4_DEVICE_FAMILIES = DEVICE_FAMILIES;

/** Pull every equipment key out of an `extractCaseDetails` pipe record. */
export function pipeDeviceFieldsFrom(geo = {}) {
  const out = {};
  for (const k of ALL_DEVICE_FIELDS) {
    out[k] = geo[k] ?? (TRACER_FIELDS.includes(k)
      || CONTROLLER_STRING_FIELDS.includes(k)
      || PUMP_MAP_LIST_FIELDS.includes(k) ? '' : 0);
  }
  return out;
}

/**
 * Emit the top-level point-element blocks for the four devices whose physics
 * lives in `chflow-1d-point-elements` (jet pump / PCP / PGL / separator).
 * Keys are the kernel's exact names from `pointElementsApp.cpp`; each block
 * entry is named after its source pipe, so one GUI pipe maps to one element.
 * No device fields => no blocks (plain-pipe byte identity preserved).
 */
export function deviceBlocksFromModel(model) {
  const rho = fmt((model.fluid || {}).rho ?? 850);
  const lines = [];
  const active = (key) => model.pipes.filter((p) => Number(p[key]) > 0);
  const emit = (block, entries) => {
    if (!entries.length) return;
    lines.push('', block, '{', ...entries, '}');
  };

  emit('jetPumps', active('jetNozzleArea').map((p) => {
    let b = `rho ${rho}; nozzleArea ${fmt(p.jetNozzleArea)}; ` +
      `throatArea ${fmt(p.jetThroatArea)}; throatLength ${fmt(p.jetThroatLength)}; ` +
      `frictionFactor ${fmt(p.jetFrictionFactor)}; motiveRate ${fmt(p.jetMotiveRate)}; ` +
      `dischargePressure ${fmt(p.jetDischargePressure)};`;
    b += Number(p.jetSuctionRate) > 0
      ? ` suctionRate ${fmt(p.jetSuctionRate)};`
      : ` suctionPressure ${fmt(p.jetSuctionPressure)};`;
    return `    ${p.name} { ${b} }`;
  }));

  emit('pcpPumps', active('pcpCavityVolume').map((p) => {
    let b = `rho ${rho}; cavitiesPerRev ${fmt(p.pcpCavitiesPerRev)}; ` +
      `cavityVolume ${fmt(p.pcpCavityVolume)}; rpm ${fmt(p.pcpRpm)}; ` +
      `slip ${fmt(p.pcpSlip)};`;
    b += Number(p.pcpDischargePressure) > 0 && Number(p.pcpIntakePressure) > 0
      ? ` dischargePressure ${fmt(p.pcpDischargePressure)}; intakePressure ${fmt(p.pcpIntakePressure)};`
      : ` pressureRise ${fmt(p.pcpPressureRise)};`;
    return `    ${p.name} { ${b} }`;
  }));

  emit('plungerGasLifts', active('pglGasVolumePerCycle').map((p) => {
    const b = `gasVolumePerCycle ${fmt(p.pglGasVolumePerCycle)}; ` +
      `referencePressure ${fmt(p.pglReferencePressure)}; ` +
      `gasDensityAtReference ${fmt(p.pglGasDensityAtReference)}; ` +
      `cyclePeriod ${fmt(p.pglCyclePeriod)}; openWindow ${fmt(p.pglOpenWindow)}; ` +
      `releaseDepth ${fmt(p.pglReleaseDepth)}; ` +
      `casingSurfacePressure ${fmt(p.pglCasingSurfacePressure)}; ` +
      `tubingSurfacePressure ${fmt(p.pglTubingSurfacePressure)}; ` +
      `liquidDensity ${fmt(p.pglLiquidDensity)}; ` +
      `liftDomePressure ${fmt(p.pglDomePressure)}; liftAreaRatio ${fmt(p.pglAreaRatio)}; ` +
      `liftSpringPressure ${fmt(p.pglSpringPressure)}; ` +
      `liftPortDiameter ${fmt(p.pglPortDiameter)}; ` +
      `liftDischargeCoeff ${fmt(p.pglDischargeCoeff)}; liftKappa ${fmt(p.pglKappa)};`;
    return `    ${p.name} { ${b} }`;
  }));

  emit('separators', active('sepFeedRate').map((p) =>
    `    ${p.name} { feedRate ${fmt(p.sepFeedRate)}; pressure ${fmt(p.sepPressure)}; ` +
    `temperature ${fmt(p.sepTemperature)}; efficiency ${fmt(p.sepEfficiency)}; ` +
    `dP ${fmt(p.sepDP)}; ` +
    `fluid { blackoil { gasGravity ${fmt(p.sepGasGravity)}; ` +
    `oilDensity ${fmt(p.sepOilDensity)}; gor ${fmt(p.sepGor)}; ` +
    `waterCut ${fmt(p.sepWaterCut)}; } } }`,
  ));

  // ---- §5.281 油嘴三族 + 多相泵图（键名照 pointElementsApp.cpp）----------
  emit('chokes', active('chokeArea').map((p) => {
    let b = `phase ${CHOKE_PHASE_WORDS[Number(p.chokePhase) > 0 ? 1 : 0]}; ` +
      `area ${fmt(p.chokeArea)}; dischargeCoeff ${fmt(p.chokeCd)}; ` +
      `upstreamPressure ${fmt(p.chokePUp)}; ` +
      `downstreamPressure ${fmt(p.chokePDn)}; rho ${fmt(p.chokeRho)};`;
    // 内核 getScalarOr 缺省 0：等于缺省即静默，回读缺省再序列化恒等。
    if (Number(p.chokeKappa) > 0) b += ` kappa ${fmt(p.chokeKappa)};`;
    if (Number(p.chokeVaporP) > 0) b += ` vaporPressure ${fmt(p.chokeVaporP)};`;
    return `    ${p.name} { ${b} }`;
  }));

  emit('apiChokes', active('apiChokeDiameter').map((p) => {
    let b = `theory ${API_CHOKE_THEORY_WORDS[Number(p.apiChokeTheory) > 0 ? 1 : 0]}; ` +
      `phase ${CHOKE_PHASE_WORDS[Number(p.apiChokeGas) > 0 ? 1 : 0]}; ` +
      `diameter ${fmt(p.apiChokeDiameter)}; ` +
      `upstreamPressure ${fmt(p.apiChokePUp)}; ` +
      `downstreamPressure ${fmt(p.apiChokePDn)};`;
    // 内核缺省：upstreamTemperature/gasSpecificGravity/rho/dischargeCoeff=0，
    // compressibility=1，kappa=1.3。等于缺省静默（0=absent 同族语义）。
    if (Number(p.apiChokeTUp) > 0) b += ` upstreamTemperature ${fmt(p.apiChokeTUp)};`;
    if (Number(p.apiChokeGg) > 0) b += ` gasSpecificGravity ${fmt(p.apiChokeGg)};`;
    if (Number(p.apiChokeZ) > 0 && Number(p.apiChokeZ) !== 1) {
      b += ` compressibility ${fmt(p.apiChokeZ)};`;
    }
    if (Number(p.apiChokeKappa) > 0 && Number(p.apiChokeKappa) !== 1.3) {
      b += ` kappa ${fmt(p.apiChokeKappa)};`;
    }
    if (Number(p.apiChokeRho) > 0) b += ` rho ${fmt(p.apiChokeRho)};`;
    if (Number(p.apiChokeCd) > 0) b += ` dischargeCoeff ${fmt(p.apiChokeCd)};`;
    return `    ${p.name} { ${b} }`;
  }));

  emit('twoPhaseChokes', active('tpChokeDiameter').map((p) => {
    const w = TWO_PHASE_CHOKE_THEORY_WORDS[
      Math.max(0, Math.min(TWO_PHASE_CHOKE_THEORY_WORDS.length - 1,
        Math.round(Number(p.tpChokeTheory) || 0)))];
    return `    ${p.name} { theory ${w}; upstreamPressure ${fmt(p.tpChokePUp)}; ` +
      `diameter ${fmt(p.tpChokeDiameter)}; gasLiquidRatio ${fmt(p.tpChokeGlr)}; }`;
  }));

  // 多相泵图：开关是 operatingGvf>0，且 5 张表至少 gvfGrid 非空（内核
  // getScalarList 缺键即拒，GUI 侧宁可不发也不产出跑不通的块）。
  emit('multiphasePumpMaps', model.pipes.filter((p) => Number(p.mpOperatingGvf) > 0
    && PUMP_MAP_LIST_FIELDS.every((k) => normalizeNumList(p[k]))).map((p) => {
    const list = (k) => `${PUMP_MAP_LIST_KERNEL_KEYS[k]} `
      + `( ${normalizeNumList(p[k])} );`;
    return `    ${p.name} { ${list('mpGvfGrid')} ${list('mpFnGrid')} ` +
      `${list('mpFlow')} ${list('mpDp')} ${list('mpPower')} ` +
      `operatingGvf ${fmt(p.mpOperatingGvf)}; operatingFn ${fmt(p.mpOperatingFn)}; }`;
  }));

  return lines.length ? lines.join('\n') + '\n' : '';
}

/**
 * Emit the thermal keys of one pipe, in kernel order. Returns '' when the pipe
 * declares nothing thermal, so a plain pipe keeps the exact M5 byte stream
 * (this is the same 0=absent rule the device keys follow).
 *
 * `insulation{}` is emitted as a nested dictionary even though the editor
 * model carries it flat: the kernel reads `insulation { innerRadius ...;
 * thickness {...}; conductivity {...}; }` and `getScalarList` needs the braces.
 *
 * The wall model is emitted as the WORD, not the code, because that is the
 * grammar `network.cpp` parses; `wallModel` stays numeric in the model so the
 * property grid can be a plain number the way every other field is.
 */
export function thermalFieldsOf(p = {}) {
  if (!thermalDeclared(p)) return '';
  let s = '';
  const jt = Number(p.jouleThomson) || 0;
  if (p.jouleThomsonEos) {
    s += ` jouleThomson ${p.jouleThomsonEosSrk ? 'eosSrk' : 'eos'};`;
  } else if (jt) {
    s += ` jouleThomson ${fmt(jt)};`;
  }
  const U = Number(p.wallHeatTransfer) || 0;
  if (U > 0) s += ` wallHeatTransfer ${fmt(U)};`;
  const segs = Array.isArray(p.wallHeatTransferSegments)
    ? p.wallHeatTransferSegments.map(Number) : [];
  if (segs.length) {
    // LISTS are parenthesised in this dictionary grammar, not braced: `{}` is
    // a block, and `getScalarList` reads Kind::list only. Braces here would
    // parse as an empty block and the kernel would report 0 segments.
    s += ` wallHeatTransferSegments (${segs.map(fmt).join(' ')});`;
  }
  if (insulationDeclared(p)) {
    const th = p.insulThickness.map(Number);
    const kd = p.insulConductivity.map(Number);
    let ins = `innerRadius ${fmt(p.insulInnerRadius)}; ` +
      `thickness (${th.map(fmt).join(' ')}); ` +
      `conductivity (${kd.map(fmt).join(' ')});`;
    if (Number(p.insulOuterFilm) > 0) {
      ins += ` outerCoefficient ${fmt(p.insulOuterFilm)};`;
    }
    s += ` insulation { ${ins} };`;
  }
  const model = Number(p.wallModel) || 0;
  if (model === WALL_MODEL.geothermal) {
    s += ' wallModel geothermal;';
  } else if (model === WALL_MODEL.constant) {
    s += ' wallModel constant;';
  }
  if (Number(p.wallTemperature)) s += ` wallTemperature ${fmt(p.wallTemperature)};`;
  if (Number(p.surfaceTemperature)) {
    s += ` surfaceTemperature ${fmt(p.surfaceTemperature)};`;
  }
  if (Number(p.geothermalGradient)) {
    s += ` geothermalGradient ${fmt(p.geothermalGradient)};`;
  }
  if (Number(p.heatCapacity)) s += ` heatCapacity ${fmt(p.heatCapacity)};`;
  // Increment 5c (G6e): the heat-exchanger card. The GUI keeps it flat
  // (`hxType` / `hxCapacity` / `hxTemperature` in C / `hxPosition` in m); the
  // writer rebuilds the nested block. An empty `hxType` is silent (no card).
  const hxType = String(p.hxType || '').trim();
  if (hxType === 'setpoint' || hxType === 'controlled') {
    let hx = ` type ${hxType};`;
    if (Number(p.hxCapacity)) hx += ` capacity ${fmt(p.hxCapacity)};`;
    if (Number(p.hxTemperature) && hxType === 'setpoint') {
      hx += ` temperature ${fmt(p.hxTemperature)};`;
    }
    if (Number(p.hxPosition)) hx += ` absPosition ${fmt(p.hxPosition)};`;
    s += ` heatExchanger {${hx} };`;
  }
  return s;
}

/**
 * Increments 5/6/7 emitters: the kernel reads these as NESTED blocks
 * (`controllers { type pid; ... }`, `leak { on 1; ... }`,
 * `tracerInjection { NAME c; }`), not flat keys — a flat `controllerType` is
 * an unknown pipe key the kernel never reads. Same assembly idiom as
 * thermalFieldsOf: flat GUI state in, kernel grammar out, 0/absent = silent.
 */
export function controllerFieldsOf(p = {}) {
  const t = Number(p.controllerType) || 0;
  if (!CONTROLLER_TYPE_WORDS[t]) return '';
  let s = ` controllers { type ${CONTROLLER_TYPE_WORDS[t]};`;
  if (Number(p.controllerKp) > 0) s += ` kp ${fmt(p.controllerKp)};`;
  if (Number(p.controllerKi) > 0) s += ` ki ${fmt(p.controllerKi)};`;
  if (Number(p.controllerKd) > 0) s += ` kd ${fmt(p.controllerKd)};`;
  if (Number(p.controllerSetpoint) > 0) s += ` setpoint ${fmt(p.controllerSetpoint)};`;
  // kernel default mode is 1 (Auto); anything else is declared explicitly.
  const mode = Number(p.controllerMode) || 0;
  if (mode > 1) s += ` mode ${Math.round(mode)};`;
  // OLGA 扩展键：等于内核缺省即静默（未定义 = NaN = 静默），顺序照 grammar。
  const dev = (key) => {
    const n = Number(p[key]);
    return Number.isFinite(n) && n !== CONTROLLER_DEFAULTS[key] ? n : null;
  };
  const bias = dev('controllerBias');
  if (bias !== null) s += ` bias ${fmt(bias)};`;
  const minSignal = dev('controllerMinSignal');
  if (minSignal !== null) s += ` minSignal ${fmt(minSignal)};`;
  const maxSignal = dev('controllerMaxSignal');
  if (maxSignal !== null) s += ` maxSignal ${fmt(maxSignal)};`;
  const maxChange = dev('controllerMaxChange');
  if (maxChange !== null) s += ` maxChange ${fmt(maxChange)};`;
  const openingTime = dev('controllerOpeningTime');
  if (openingTime !== null) s += ` openingTime ${fmt(openingTime)};`;
  const closingTime = dev('controllerClosingTime');
  if (closingTime !== null) s += ` closingTime ${fmt(closingTime)};`;
  const manualOutput = dev('controllerManualOutput');
  if (manualOutput !== null) s += ` manualOutput ${fmt(manualOutput)};`;
  // 字符串键：只有显式 'below' 才发出（'above' 是内核缺省）。
  if (String(p.controllerOpenMode || '').trim() === 'below') s += ' openMode below;';
  const delay = dev('controllerDelay');
  if (delay !== null) s += ` delay ${fmt(delay)};`;
  const reset = dev('controllerReset');
  if (reset !== null) s += ` reset ${fmt(reset)};`;
  // Increment 5b：信号族键。引用键（secondary/highFrom/lowFrom/input）存
  // 目标管名，空即静默；词键等于内核缺省即静默。
  const word = (key) => String(p[key] || '').trim();
  const sec = word('controllerSecondary');
  if (sec) s += ` secondary ${sec};`;
  const minSetpoint = dev('controllerMinSetpoint');
  if (minSetpoint !== null) s += ` minSetpoint ${fmt(minSetpoint)};`;
  const maxSetpoint = dev('controllerMaxSetpoint');
  if (maxSetpoint !== null) s += ` maxSetpoint ${fmt(maxSetpoint)};`;
  const highFrom = word('controllerHighFrom');
  if (highFrom) s += ` highFrom ${highFrom};`;
  const lowFrom = word('controllerLowFrom');
  if (lowFrom) s += ` lowFrom ${lowFrom};`;
  if (word('controllerInitialController') === 'low') s += ' initialController low;';
  const lowLimit = dev('controllerLowLimit');
  if (lowLimit !== null) s += ` lowLimit ${fmt(lowLimit)};`;
  const highLimit = dev('controllerHighLimit');
  if (highLimit !== null) s += ` highLimit ${fmt(highLimit)};`;
  const fn = word('controllerFunction');
  if (fn) s += ` function ${fn};`;
  const inp = word('controllerInput');
  if (inp) s += ` input ${inp};`;
  if (word('controllerMeasure') === 'flow') s += ' measure flow;';
  // Increment 5c: PMCAS, the moving average of the primary variable. The
  // window is an integer count of committed samples; 0 (the kernel default) is
  // silent, 1 is the identity, N>1 smooths.
  const pmcas = Number(p.controllerPmcasWindow) || 0;
  if (pmcas >= 1) s += ` pmcas ${Math.round(pmcas)};`;
  // Increment 5c: 末六员的键。词键等于内核缺省即静默;列表键存数组,
  // 空数组静默,发出时走 `( a b c )` 语法(同 wallHeatTransferSegments)。
  if (word('controllerSelectionMode') === 'high') s += ' selectionMode high;';
  const amp1 = dev('controllerAmp1');
  if (amp1 !== null) s += ` amp1 ${fmt(amp1)};`;
  const amp2 = dev('controllerAmp2');
  if (amp2 !== null) s += ` amp2 ${fmt(amp2)};`;
  const normRange = dev('controllerNormRange');
  if (normRange !== null) s += ` normRange ${fmt(normRange)};`;
  if (word('controllerRangeCheck') === 'on') s += ' rangeCheck on;';
  const tx = Array.isArray(p.controllerTableX)
    ? p.controllerTableX.map(Number).filter(Number.isFinite) : [];
  const ty = Array.isArray(p.controllerTableY)
    ? p.controllerTableY.map(Number).filter(Number.isFinite) : [];
  if (tx.length) s += ` tableX (${tx.map(fmt).join(' ')});`;
  if (ty.length) s += ` tableY (${ty.map(fmt).join(' ')});`;
  const rhoS = dev('controllerRhoSurface');
  if (rhoS !== null) s += ` rhoSurface ${fmt(rhoS)};`;
  const ou = word('controllerOutputUnit');
  if (ou && ou !== 'Sm3/s') s += ` outputUnit ${ou};`;
  const co = Array.isArray(p.controllerCoefficients)
    ? p.controllerCoefficients.map(Number).filter(Number.isFinite) : [];
  if (co.length) s += ` coefficients (${co.map(fmt).join(' ')});`;
  return s + ' };';
}

export function leakFieldsOf(p = {}) {
  if (!Number(p.leakOn)) return '';
  const d = Number(p.leakDiameter) || 0;
  if (!(d > 0)) return ''; // kernel refuses on 1 without a bore; stay silent
  let s = ' leak { on 1;';
  s += ` diameter ${fmt(d)};`;
  const cd = Number(p.leakDischargeCoeff) || 0;
  if (cd > 0) s += ` Cd ${fmt(cd)};`;
  return s + ' };';
}

/**
 * The GUI carries one injected species per pipe (the field is the NAME); the
 * kernel wants `tracerInjection { NAME concentration; }`. Concentration 1 is
 * the honest default: a named injection at unit strength.
 */
export function tracerFieldsOf(p = {}) {
  const name = String(p.tracerInjection || '').trim().replace(/[;{}()]/g, '');
  if (!name) return '';
  return ` tracerInjection { ${name} 1; };`;
}

/** Case-level `tracers{}`: the union of every pipe's injected species. */
export function tracersBlockOf(model = {}) {
  const names = [];
  for (const p of model.pipes || []) {
    const n = String(p.tracerInjection || '').trim().replace(/[;{}()]/g, '');
    if (n && !names.includes(n)) names.push(n);
  }
  if (!names.length) return '';
  return ['', 'tracers', '{',
    `    count ${names.length};`,
    `    names (${names.join(' ')});`,
    '}'].join('\n');
}

/**
 * Serialize the editor model into a ChuanFlow dictionary. Emits the explicit
 * `node=` key on sources and the full pipe geometry, so the text is directly
 * runnable by the C++ solver (steady) and transient engine (when time is set).
 */

/** §5.306: per-pipe holdup-correlation / flow-pattern / rheology keys. Only
 * non-default values are emitted so a plain pipe keeps the M5 byte stream
 * (defaults match network.cpp: correlation 0 = BB, flowPattern -1 = map). */
function pipeCorrelationFields(p) {
  let s = '';
  if (p.correlation) s += ` correlation ${p.correlation};`;
  if (Number(p.flowPattern) >= 0) s += ` flowPattern ${Math.round(Number(p.flowPattern))};`;
  if (p.flowPatternMap) s += ` flowPatternMap ${p.flowPatternMap};`;
  if (p.hbGriffith) s += ` hbGriffith ${p.hbGriffith};`;
  if (Number(p.flowIndex) > 0) s += ` flowIndex ${fmt(p.flowIndex)}; consistency ${fmt(p.consistency)};`;
  if (Number(p.yieldStress) > 0) s += ` yieldStress ${fmt(p.yieldStress)};`;
  return s;
}

export function networkToCaseText(model) {
  const f = model.fluid || { rho: 850, mu: 0.1 };
  const bo = f.blackoil;
  // §5.304b: merge blackoil INTO the fluid block — Dictionary.cpp lets the
  // second same-named block shadow the first, so two `fluid{}` blocks would
  // drop rho from the loader's view.
  const boLine = bo
    ? `fluid { rho ${fmt(f.rho)}; mu ${fmt(f.mu)}; blackoil { gasGravity ${fmt(bo.gasGravity)}; oilDensity ${fmt(bo.oilDensity)}; gor ${fmt(bo.gor)}; waterCut ${fmt(bo.waterCut)}; temperature ${fmt(bo.temperature)}; surfaceTension ${fmt(bo.surfaceTension)}; } }`
    : '';
  const lines = [
    '// generated by ChuanFlow GUI drag editor',
    'solver { type steadyNetwork; }',
    ...(boLine ? [boLine] : [`fluid { rho ${fmt(f.rho)}; mu ${fmt(f.mu)}; }`]),
    '',
    'nodes',
    '{',
  ];
  for (const n of model.nodes) {
    lines.push(
      n.pressure === null || n.pressure === undefined
        ? `    ${n.name} {}`
        : `    ${n.name} { pressure ${fmt(n.pressure)}; }`,
    );
  }
  lines.push('}', '', 'pipes', '{');
  for (const p of model.pipes) {
    // inline equipment (valve / pump curve) only when present (0 = absent),
    // so a plain pipe serializes byte-identically to the M5 output
    let fields =
      `from ${p.from}; to ${p.to}; length ${fmt(p.length)}; ` +
      `diameter ${fmt(p.diameter)}; roughness ${fmt(p.roughness)}; elevation ${fmt(p.elevation)};${pipeCorrelationFields(p)}`;
    if (p.valve) fields += ` valve ${fmt(p.valve)};`;
    fields += valveCloseFieldsOf(p);
    // P0 valve family: only emitted when declared, so a plain pipe keeps the
    // exact M5 byte stream. `fcv` is a signed rate (negative = to -> from).
    if (Number(p.fcv)) fields += ` fcv ${fmt(p.fcv)};`;
    if (Number(p.blockValve)) fields += ' blockValve 1;';
    if (Number(p.checkValve)) fields += ' checkValve 1;';
    if (p.pumpHead) fields += ` pumpHead ${fmt(p.pumpHead)};`;
    if (p.pumpRate) fields += ` pumpRate ${fmt(p.pumpRate)};`;
    if (p.pumpShutoffHead) fields += ` pumpShutoffHead ${fmt(p.pumpShutoffHead)};`;
    if (p.pumpStages) fields += ` pumpStages ${fmt(p.pumpStages)};`;
    if (p.pumpSpeed) fields += ` pumpSpeed ${fmt(p.pumpSpeed)};`;
    for (const key of DEVICE_FIELDS) {
      // §5.726 (MSCHEMA): only schema-flat fields are kernel pipe keys. E4
      // point-element fields (jet*/pcp*/pgl*/sep*/choke*/apiChoke*/tpChoke*/
      // mp*) live ONLY inside their top-level block (deviceBlocksFromModel)
      // and must not leak into the pipe entry as unknown flat keys.
      if (!isFlatPipeField(key)) continue;
      if (p[key]) fields += ` ${key} ${fmt(p[key])};`;
    }
    // Increments 5/6/7: controller / leak / tracer as NESTED kernel blocks
    // (the kernel's `controllers{}`/`leak{}`/`tracerInjection{}` grammar; a
    // flat key would parse but be read by nothing). 0/absent = silent, so a
    // plain pipe keeps the exact M5 byte stream.
    fields += controllerFieldsOf(p) + leakFieldsOf(p) + tracerFieldsOf(p);
    // Thermal keys last: they are pipe properties, not equipment, and a pipe
    // that declares none keeps the exact M5 byte stream.
    fields += thermalFieldsOf(p);
    lines.push(`    ${p.name} { ${fields} }`);
  }
  lines.push('}');
  // Case-level tracer set: the kernel refuses a pipe `tracerInjection{}` when
  // the case declares no `tracers{}`, so the union is emitted with the pipes.
  const tracersBlock = tracersBlockOf(model);
  if (tracersBlock) lines.push(tracersBlock);
  lines.push('', 'sources', '{');
  for (const s of model.sources) {
    lines.push(`    ${s.name} { node ${s.node}; rate ${fmt(s.rate)}; }`);
  }
  lines.push('}');

  // E4 point-element blocks (jet pump / PCP / PGL / separator). Absent when
  // no such device is present, so plain-pipe output stays byte-identical.
  const blocks = deviceBlocksFromModel(model);
  if (blocks) lines.push(blocks.trimEnd());

  const t = model.time || {};
  if (t.dt !== undefined && t.endTime !== undefined) {
    lines.push(
      '',
      `time { dt ${fmt(t.dt)}; endTime ${fmt(t.endTime)}; reportEvery ${Math.round(t.reportEvery || 1)}; }`,
    );
  }
  return lines.join('\n') + '\n';
}

// Default compliance for a free node when the drag editor runs a transient:
// the editor model carries only a fixed pressure (or none), never a tank volume
// or bulk modulus, so a free node serialized as `{}` has no storage term and the
// transient pressure matrix is singular. Supplying a declared default compliance
// makes the default model runnable; the user can override it in the raw dict.
export const TRANSIENT_NODE_DEFAULTS = {
  volume: 1,        // m³
  bulkModulus: 1e7, // Pa
  pressure: 1e5,    // Pa, free-node initial pressure
  dt: 0.1,          // s
  endTime: 10,      // s
};

/**
 * Serialize the editor model as a TRANSIENT network case. Unlike the steady
 * serialization, a fixed-pressure node becomes `fixedPressure` (the transient
 * Dirichlet port) and a free node gets a declared default volume + bulkModulus
 * so its pressure row carries a storage term (no singular matrix). A time{}
 * block is always emitted (model.time or the defaults). Point-element device
 * blocks are omitted: the transient row does not consume them.
 */
export function modelToTransientCaseText(model) {
  const f = model.fluid || { rho: 850, mu: 0.1 };
  const bo = f.blackoil;
  // §5.304b: merge blackoil INTO the fluid block — Dictionary.cpp lets the
  // second same-named block shadow the first, so two `fluid{}` blocks would
  // drop rho from the loader's view.
  const boLine = bo
    ? `fluid { rho ${fmt(f.rho)}; mu ${fmt(f.mu)}; blackoil { gasGravity ${fmt(bo.gasGravity)}; oilDensity ${fmt(bo.oilDensity)}; gor ${fmt(bo.gor)}; waterCut ${fmt(bo.waterCut)}; temperature ${fmt(bo.temperature)}; surfaceTension ${fmt(bo.surfaceTension)}; } }`
    : '';
  const D = TRANSIENT_NODE_DEFAULTS;
  const lines = [
    '// generated by ChuanFlow GUI drag editor (transient)',
    'solver { type transientNetwork; }',
    ...(boLine ? [boLine] : [`fluid { rho ${fmt(f.rho)}; mu ${fmt(f.mu)}; }`]),
    '',
    'nodes',
    '{',
  ];
  for (const n of model.nodes) {
    lines.push(
      n.pressure === null || n.pressure === undefined
        ? `    ${n.name} { pressure ${fmt(D.pressure)}; volume ${fmt(D.volume)}; `
          + `bulkModulus ${fmt(D.bulkModulus)}; liquidFraction 1; }`
        : `    ${n.name} { fixedPressure ${fmt(n.pressure)}; }`,
    );
  }
  lines.push('}', '', 'pipes', '{');
  for (const p of model.pipes) {
    let fields =
      `from ${p.from}; to ${p.to}; length ${fmt(p.length)}; ` +
      `diameter ${fmt(p.diameter)}; roughness ${fmt(p.roughness)}; elevation ${fmt(p.elevation)};${pipeCorrelationFields(p)}`;
    if (p.valve) fields += ` valve ${fmt(p.valve)};`;
    fields += valveCloseFieldsOf(p);
    if (Number(p.fcv)) fields += ` fcv ${fmt(p.fcv)};`;
    if (Number(p.blockValve)) fields += ' blockValve 1;';
    if (Number(p.checkValve)) fields += ' checkValve 1;';
    // A transient row carries the same thermal keys: the transient thermal
    // block (twoFluid.cpp:3718) reads wallHeatTransfer off the same dict, and
    // 24 march segments is that block's own constant. The controller / leak /
    // tracer families are transient devices by design (the steady march
    // ignores controllers), so the nested blocks ride here too.
    fields += controllerFieldsOf(p) + leakFieldsOf(p) + tracerFieldsOf(p);
    fields += thermalFieldsOf(p);
    lines.push(`    ${p.name} { ${fields} }`);
  }
  lines.push('}');
  const tracersBlockT = tracersBlockOf(model);
  if (tracersBlockT) lines.push(tracersBlockT);
  lines.push('', 'sources', '{');
  for (const s of model.sources) {
    lines.push(`    ${s.name} { node ${s.node}; rate ${fmt(s.rate)}; }`);
  }
  lines.push('}');
  const t = model.time || {};
  const dt = t.dt !== undefined ? t.dt : D.dt;
  const endTime = t.endTime !== undefined ? t.endTime : D.endTime;
  lines.push('', `time { dt ${fmt(dt)}; endTime ${fmt(endTime)}; reportEvery ${Math.round(t.reportEvery || 1)}; }`);
  return lines.join('\n') + '\n';
}

/**
 * Transient what-if parameters (U10 / §5.137). Each entry maps a UI label to
 * a precise dictionary location. `section` decides which target list the GUI
 * offers; `global` parameters need no target at all.
 */
export const TRANSIENT_WHAT_IF_PARAMS = [
  { value: 'valveCloseStart', label: '关阀开始 (s)', section: 'pipes', block: 'valveClose', key: 'start' },
  { value: 'valveCloseEnd', label: '关阀结束 (s)', section: 'pipes', block: 'valveClose', key: 'end' },
  { value: 'closedK', label: '关闭阻力 K', section: 'pipes', block: 'valveClose', key: 'closedK' },
  { value: 'valveOpenStart', label: '开阀开始 (s)', section: 'pipes', block: 'valveOpen', key: 'start' },
  { value: 'valveOpenEnd', label: '开阀结束 (s)', section: 'pipes', block: 'valveOpen', key: 'end' },
  { value: 'scheduleOpenRate', label: '源注入率 (m³/s)', section: 'sources', block: 'schedule', key: 'scheduleOpenRate' },
  { value: 'scheduleCloseStart', label: '源关闭开始 (s)', section: 'sources', block: 'schedule', key: 'scheduleCloseStart' },
  { value: 'scheduleCloseEnd', label: '源关闭结束 (s)', section: 'sources', block: 'schedule', key: 'scheduleCloseEnd' },
  { value: 'scheduleOpenStart', label: '源重启开始 (s)', section: 'sources', block: 'schedule', key: 'scheduleOpenStart' },
  { value: 'scheduleOpenEnd', label: '源重启结束 (s)', section: 'sources', block: 'schedule', key: 'scheduleOpenEnd' },
  { value: 'endTime', label: '终止时间 (s)', section: 'time', block: 'time', key: 'endTime' },
  { value: 'dt', label: '时间步 (s)', section: 'time', block: 'time', key: 'dt' },
  { value: 'reportEvery', label: '报告间隔 (步)', section: 'time', block: 'time', key: 'reportEvery' },
];

const NUMBER_RE = '[-+]?(?:\\d+\\.?\\d*|\\.\\d+)(?:[eE][-+]?\\d+)?';

/** Locate `{ ... }` matching the opening brace at `open`, skipping // comments. */
function braceEnd(text, open) {
  let depth = 0;
  for (let i = open; i < text.length; i++) {
    if (text[i] === '/' && text[i + 1] === '/') {
      const eol = text.indexOf('\n', i);
      i = eol < 0 ? text.length : eol;
      continue;
    }
    if (text[i] === '{') depth++;
    else if (text[i] === '}' && --depth === 0) return i;
  }
  return -1;
}

function blockBody(text, name, from = 0) {
  const m = new RegExp(`\\b${name}\\s*\\{`).exec(text.slice(from));
  if (!m) return null;
  const open = from + m.index + m[0].length - 1;
  const end = braceEnd(text, open);
  return end < 0 ? null : { body: text.slice(open + 1, end), start: open + 1, end };
}

function namedEntry(text, section, name) {
  const sec = blockBody(text, section);
  if (!sec) return null;
  const m = new RegExp(`\\b${name}\\s*\\{`).exec(sec.body);
  if (!m) return null;
  const open = sec.start + m.index + m[0].length - 1;
  const end = braceEnd(text, open);
  return end < 0 ? null : { body: text.slice(open + 1, end), start: open + 1, end };
}

function replaceNumber(body, key, value) {
  const re = new RegExp(`(\\b${key}\\s+)(${NUMBER_RE})(\\s*;)`);
  if (!re.test(body)) return null;
  return body.replace(re, `$1${value}$3`);
}

/**
 * Apply one transient what-if override to a case-dictionary TEXT, changing
 * exactly one number and leaving every other byte untouched. The transient
 * sweeps operate on the raw dictionary rather than the editor model because
 * tank volume, bulk modulus and valve/source schedules cannot be faithfully
 * reconstructed from the model — this is the honest counterpart of the
 * steady sweep's model serialization. Throws on an unsupported parameter,
 * missing target entry, non-finite value or a key that is not present.
 */
export function applyWhatIfOverrides(caseText, param, target, value) {
  const spec = TRANSIENT_WHAT_IF_PARAMS.find((p) => p.value === param);
  if (!spec) throw new Error(`unsupported what-if parameter: ${param}`);
  const v = Number(value);
  if (!Number.isFinite(v)) throw new Error(`what-if value is not finite: ${value}`);
  if (spec.section === 'time') {
    const timeBlock = blockBody(caseText, 'time');
    if (!timeBlock) throw new Error('case has no time{} block');
    const changed = replaceNumber(timeBlock.body, spec.key, v);
    if (changed === null) throw new Error(`time{} has no ${spec.key} key`);
    return caseText.slice(0, timeBlock.start) + changed + caseText.slice(timeBlock.end);
  }
  if (!target) throw new Error(`what-if ${param} needs a target entry`);
  const entry = namedEntry(caseText, spec.section, target);
  if (!entry) throw new Error(`case has no ${spec.section} entry named ${target}`);
  let block = entry;
  const isStartEnd = spec.key.endsWith('Start') || spec.key.endsWith('End');
  if (spec.section === 'sources') {
    // sources.<name>.schedule { openRate; close { start; end; }; open { ... }; }
    const sched = blockBody(entry.body, 'schedule');
    if (!sched) throw new Error(`source ${target} has no schedule{} block`);
    block = { body: sched.body, start: entry.start + sched.start, end: entry.start + sched.end };
    if (isStartEnd) {
      const inner = spec.key.startsWith('scheduleClose') ? 'close' : 'open';
      const sub = blockBody(block.body, inner);
      if (!sub) throw new Error(`source ${target} has no schedule.${inner}{} block`);
      block = { body: sub.body, start: block.start + sub.start, end: block.start + sub.end };
    }
  } else if (spec.section === 'pipes') {
    // pipes.<name>.valveClose { start; end; closedK; } / valveOpen { start; end; }
    const sub = blockBody(entry.body, spec.block);
    if (!sub) throw new Error(`pipe ${target} has no ${spec.block}{} block`);
    block = { body: sub.body, start: entry.start + sub.start, end: entry.start + sub.end };
  }
  const lookupKey = isStartEnd ? (spec.key.endsWith('Start') ? 'start' : 'end')
    : spec.key === 'scheduleOpenRate' ? 'openRate' : spec.key;
  const changed = replaceNumber(block.body, lookupKey, v);
  if (changed === null) throw new Error(`entry ${target} has no ${lookupKey} key`);
  return caseText.slice(0, block.start) + changed + caseText.slice(block.end);
}

/**
 * Apply a scenario's whole override list to a transient dictionary, one
 * what-if at a time (each edit re-scans the previous result, so multi-key
 * scenarios compose exactly like the kernel reads them). Throws with the
 * offending override index.
 */
export function applyScenarioOverrides(caseText, overrides) {
  let text = caseText;
  (overrides || []).forEach((o, i) => {
    try {
      text = applyWhatIfOverrides(text, o.param, o.target, o.value);
    } catch (e) {
      throw new Error(`工况第 ${i + 1} 项 (${o.param}${o.target ? ` @${o.target}` : ''}=${o.value}) 失败: ${e.message || e}`);
    }
  });
  return text;
}

/**
 * Replace a nodal case's whole top-level ipr{} block with a linear inflow of
 * productivity index `j` at reservoir pressure `pRes`, leaving every other
 * byte (fluid/well/solve/wellhead) untouched. Each such run's working point
 * lies on the wellbore's VLP curve - this is the nodal sampler's text edit.
 * Throws when the case has no balanced ipr{} block.
 */
export function iprLinearVariant(caseText, pRes, j) {
  const m = /\bipr\s*\{/.exec(caseText);
  if (!m) throw new Error('nodal 字典缺少 ipr{} 块');
  const open = m.index + m[0].length - 1;
  const close = braceEnd(caseText, open);
  if (close < 0) throw new Error('ipr{} 花括号不平衡');
  const block = `ipr {\n` +
    `    form              linear;\n` +
    `    reservoirPressure ${pRes};\n` +
    `    productivityIndex ${j};\n` +
    `}`;
  return caseText.slice(0, m.index) + block + caseText.slice(close + 1);
}

/**
 * Arbitrary-plane clip: keep the cells whose centroid sits on the low side of
 * the plane with unit normal `normal`. `frac` (0..1) slides the plane between
 * the lowest and highest centroid projections, so axis-aligned clipping is the
 * special case normal = [1,0,0]. Degenerate normals keep every cell.
 * Pure so node --test can assert against the axis clip it replaces.
 */
export function clipKeepsByPlane(cells, points, normal, frac) {
  const len = Math.hypot(normal[0], normal[1], normal[2]);
  if (!Number.isFinite(len) || len < 1e-12) return cells.map(() => true);
  const nx = normal[0] / len;
  const ny = normal[1] / len;
  const nz = normal[2] / len;
  const proj = cells.map((vids) => {
    let cx = 0, cy = 0, cz = 0;
    for (const v of vids) {
      cx += points[v].x;
      cy += points[v].y;
      cz += points[v].z;
    }
    const m = vids.length || 1;
    return nx * (cx / m) + ny * (cy / m) + nz * (cz / m);
  });
  let lo = Infinity;
  let hi = -Infinity;
  for (const s of proj) {
    lo = Math.min(lo, s);
    hi = Math.max(hi, s);
  }
  const d = lo + frac * (hi - lo || 1);
  return proj.map((s) => s <= d);
}

/**
 * Magnitude-adaptive vector thinning: keep ceil(max/2) of the strongest cells
 * (ties broken by lower index) plus floor(max/2) evenly spaced indices from
 * the remainder, so hotspots stay dense without losing coverage. Deterministic
 * and capped at maxArrows. Pure so node --test can verify the cap and the
 * always-keep-strongest contract.
 */
export function adaptiveVectorIndices(mags, maxArrows) {
  const idx = mags.map((_, i) => i);
  if (!Number.isFinite(maxArrows) || maxArrows <= 0) return [];
  if (idx.length <= maxArrows) return idx;
  const hot = Math.ceil(maxArrows / 2);
  const rest = Math.floor(maxArrows / 2);
  const byMag = [...idx].sort((a, b) => (mags[b] - mags[a]) || (a - b));
  const keep = new Set(byMag.slice(0, hot));
  const remaining = idx.filter((i) => !keep.has(i));
  if (remaining.length > 0 && rest > 0) {
    const step = remaining.length / rest;
    for (let k = 0; k < rest; k += 1) {
      keep.add(remaining[Math.min(remaining.length - 1, Math.floor(k * step))]);
    }
  }
  return [...keep].sort((a, b) => a - b);
}

/**
 * E1: point a case's `output{}` block at a fixed VTU path so the GUI can
 * render the field after the run. If an output block exists, only the `vtk`
 * word inside it is rewritten (other keys — e.g. a field list — survive);
 * otherwise a minimal output block is appended. Comment lines are ignored
 * during the scan, mirroring the engine's dictionary semantics closely
 * enough for the app-authored cases this is used on.
 */
export function upsertOutputVtk(caseText, vtuPath) {
  // find the last uncommented `output` block opener: the name and the `{`
  // may sit on the same line or on consecutive lines (dict convention)
  const lines = caseText.split('\n');
  let openIdx = -1;
  for (let i = 0; i < lines.length; i++) {
    const line = lines[i].replace(/\/\/.*$/, '').replace(/#.*$/, '');
    if (!/\boutput\b/.test(line)) continue;
    if (line.includes('{')) {
      openIdx = i;
    } else {
      for (let j = i + 1; j < lines.length; j++) {
        const nxt = lines[j].replace(/\/\/.*$/, '').replace(/#.*$/, '').trim();
        if (!nxt) continue;
        if (nxt.includes('{')) openIdx = j;
        break;
      }
    }
  }
  if (openIdx >= 0) {
    // bracket-match to the block's closing brace
    let depth = 0;
    let endIdx = -1;
    for (let i = openIdx; i < lines.length; i++) {
      const code = lines[i].replace(/\/\/.*$/, '').replace(/#.*$/, '');
      for (const ch of code) {
        if (ch === '{') depth++;
        else if (ch === '}') depth--;
      }
      if (depth <= 0 && i >= openIdx && code.includes('}')) {
        endIdx = i;
        break;
      }
    }
    if (endIdx < 0) return caseText + `\noutput\n{\n    vtk ${vtuPath};\n}\n`;
    const block = lines.slice(openIdx, endIdx + 1);
    let replaced = false;
    const rewritten = block.map((line) => {
      if (replaced) return line;
      const code = line.replace(/\/\/.*$/, '').replace(/#.*$/, '');
      const m = code.match(/(\bvtk\s+)(\S+?)(\s*;)/);
      if (m) {
        replaced = true;
        return line.replace(/(\bvtk\s+)(\S+?)(\s*;)/, `$1${vtuPath}$3`);
      }
      return line;
    });
    if (replaced) {
      lines.splice(openIdx, endIdx - openIdx + 1, ...rewritten);
      return lines.join('\n');
    }
    // output block without a vtk word: inject one after the opening line
    lines.splice(openIdx + 1, 0, `    vtk ${vtuPath};`);
    return lines.join('\n');
  }
  return caseText + `\noutput\n{\n    vtk ${vtuPath};\n}\n`;
}

/**
 * E2: replace or append a top-level dictionary block. If a block with the
 * same name exists (dict convention: the name and its `{` may share a line
 * or sit on consecutive lines), the whole block is replaced; otherwise the
 * block is appended at the end. Pure so node --test can verify the three
 * paths (replace / append / name-with-inline-brace).
 */
export function upsertDictBlock(caseText, name, innerLines) {
  const lines = caseText.split('\n');
  const blockRe = new RegExp(`\\b${name}\\b`);
  let openIdx = -1;
  for (let i = 0; i < lines.length; i++) {
    const code = lines[i].replace(/\/\/.*$/, '').replace(/#.*$/, '');
    if (!blockRe.test(code)) continue;
    if (code.includes('{')) {
      openIdx = i;
      break;
    }
    // the name may carry trailing words (e.g. `node X;`) before its own
    // brace on the next line — only treat it as a block opener when the
    // next non-empty line is exactly a `{` (top-level block convention)
    for (let j = i + 1; j < lines.length; j++) {
      const nxt = lines[j].replace(/\/\/.*$/, '').replace(/#.*$/, '').trim();
      if (!nxt) continue;
      if (nxt === '{') openIdx = j;
      break;
    }
    if (openIdx >= 0) break;
  }
  const newBlock = [`${name}`, '{', ...innerLines.map((s) => `    ${s}`), '}'];
  if (openIdx < 0) {
    const sep = caseText.endsWith('\n') ? '' : '\n';
    return caseText + sep + newBlock.join('\n') + '\n';
  }
  // bracket-match to the block's closing brace (start depth from the opener)
  let depth = 0;
  let endIdx = openIdx;
  for (let i = openIdx; i < lines.length; i++) {
    const code = lines[i].replace(/\/\/.*$/, '').replace(/#.*$/, '');
    for (const ch of code) {
      if (ch === '{') depth++;
      else if (ch === '}') depth--;
    }
    if (depth <= 0) {
      endIdx = i;
      break;
    }
  }
  lines.splice(openIdx - (lines[openIdx].trim() === '{' ? 1 : 0), endIdx - openIdx + 1 + (lines[openIdx].trim() === '{' ? 1 : 0), ...newBlock);
  return lines.join('\n');
}

/**
 * E2: remove a top-level dictionary block entirely (the inverse of
 * upsertDictBlock). Used when a flow-assurance declaration is switched off:
 * the kernel treats an absent block as byte-identical to the pre-block path,
 * so removing it (rather than emitting `enable false`) keeps the case clean.
 * Anchors the name at line start (after whitespace) to avoid matching a key
 * inside another block. Pure; returning the input unchanged when absent.
 */
export function removeDictBlock(caseText, name) {
  const lines = caseText.split('\n');
  const nameRe = new RegExp(`^\\s*${name}\\b`);
  for (let i = 0; i < lines.length; i++) {
    const code = lines[i].replace(/\/\/.*$/, '').replace(/#.*$/, '');
    if (!nameRe.test(code)) continue;
    const braceOnSame = code.includes('{');
    let openIdx = -1;
    if (braceOnSame) openIdx = i;
    else {
      for (let j = i + 1; j < lines.length; j++) {
        const nxt = lines[j].replace(/\/\/.*$/, '').replace(/#.*$/, '').trim();
        if (!nxt) continue;
        if (nxt === '{') openIdx = j;
        break;
      }
    }
    if (openIdx < 0) continue;
    let depth = 0;
    let endIdx = openIdx;
    for (let k = openIdx; k < lines.length; k++) {
      const c = lines[k].replace(/\/\/.*$/, '').replace(/#.*$/, '');
      for (const ch of c) {
        if (ch === '{') depth++;
        else if (ch === '}') depth--;
      }
      if (depth <= 0) { endIdx = k; break; }
    }
    const start = braceOnSame ? i : i;
    lines.splice(start, endIdx - start + 1);
    // drop a single blank line left where the block stood
    if (lines[start] && !lines[start].trim() && lines[start - 1] && lines[start - 1].trim()) {
      lines.splice(start, 1);
    }
    return lines.join('\n');
  }
  return caseText;
}

/**
 * E4: pure SVG glyph command generator. Returns `{ className, title, commands }`
 * where each command is `{ type, ...attrs }`; the canvas turns commands into
 * real SVG nodes and `node --test` can assert the geometry without a DOM.
 * The three P6-P8 families keep their exact pre-E4 shapes and ordering.
 */
export function deviceGlyphCommands(p, mx, my, ax, ay, bx, by) {
  const el = (type, attrs) => ({ type, ...attrs });
  const bits = (label, pairs) => {
    const out = [`${label} ${p.name}:`];
    for (const [k, v] of pairs) if (v) out.push(`${k}=${v}`);
    return out.join(' ');
  };

  if (p.liftDomePressure) {
    return {
      className: 'dev-gaslift',
      title: bits('气举阀', [['dome', p.liftDomePressure], ['Ar', p.liftAreaRatio],
        ['spring', p.liftSpringPressure], ['Cd', p.liftDischargeCoeff],
        ['kappa', p.liftKappa]]),
      commands: [
        el('path', {
          d: `M ${mx - 8},${my + 6} Q ${mx - 8},${my - 9} ${mx},${my - 9} ` +
             `Q ${mx + 8},${my - 9} ${mx + 8},${my + 6} Z`,
        }),
        el('circle', { cx: mx, cy: my + 8, r: 2.5 }),
      ],
    };
  }
  if (p.rodPlungerDiameter) {
    return {
      className: 'dev-rodpump',
      title: bits('有杆泵', [['bore', p.rodPlungerDiameter], ['stroke', p.rodStrokeLength],
        ['spm', p.rodStrokesPerMinute], ['rodD', p.rodDiameter], ['rodL', p.rodLength]]),
      commands: [
        el('rect', { x: mx - 10, y: my - 5, width: 20, height: 10 }),
        el('path', {
          d: `M ${mx},${my - 5} L ${mx},${my - 12} L ${mx + 7},${my - 12}`,
        }),
      ],
    };
  }
  // ---- P0 valve family (§5.246): flow-control / block / check ------------
  // Priority: a duty-bearing valve outranks the plain loss-coefficient glyph,
  // because the duty is what the row actually solves for.
  if (Number(p.fcv)) {
    return {
      className: 'dev-fcv',
      title: `流量控制阀 ${p.name}: fcv=${p.fcv} m3/s` +
        (p.valve ? ` (K=${p.valve})` : ''),
      commands: [
        el('polygon', { points: `${mx - 7},${my - 7} ${mx - 7},${my + 7} ${mx},${my}` }),
        el('polygon', { points: `${mx + 7},${my - 7} ${mx + 7},${my + 7} ${mx},${my}` }),
        el('line', { x1: mx, y1: my - 7, x2: mx, y2: my - 12 }),
        // the FCV marker: a cross-bar over the stem (OLGA's flow controller)
        el('line', { x1: mx - 5, y1: my - 12, x2: mx + 5, y2: my - 12 }),
      ],
    };
  }
  if (Number(p.blockValve)) {
    return {
      className: 'dev-blockvalve',
      title: `关断阀 ${p.name}: blockValve (rate = 0)`,
      commands: [
        el('polygon', { points: `${mx - 7},${my - 7} ${mx - 7},${my + 7} ${mx},${my}` }),
        el('polygon', { points: `${mx + 7},${my - 7} ${mx + 7},${my + 7} ${mx},${my}` }),
        // the shut bar across the bore, drawn perpendicular to the flow
        el('line', { x1: mx, y1: my - 12, x2: mx, y2: my + 12 }),
      ],
    };
  }
  if (Number(p.checkValve)) {
    return {
      className: 'dev-checkvalve',
      title: `单向阀 ${p.name}: checkValve (from -> to only)`,
      commands: [
        // one triangle + a seat line: the classic OLGA checkvalve glyph
        el('polygon', { points: `${mx - 6},${my - 7} ${mx - 6},${my + 7} ${mx + 4},${my}` }),
        el('line', { x1: mx + 4, y1: my - 9, x2: mx + 4, y2: my + 9 }),
      ],
    };
  }
  if (p.valve) {
    return {
      className: 'dev-valve',
      title: `节流阀 ${p.name}: valve K=${p.valve}`,
      commands: [
        el('polygon', { points: `${mx - 7},${my - 7} ${mx - 7},${my + 7} ${mx},${my}` }),
        el('polygon', { points: `${mx + 7},${my - 7} ${mx + 7},${my + 7} ${mx},${my}` }),
        el('line', { x1: mx, y1: my - 7, x2: mx, y2: my - 12 }),
      ],
    };
  }
  if (p.pumpHead || p.pumpRate) {
    const dx = bx - ax;
    const dy = by - ay;
    const len = Math.hypot(dx, dy) || 1;
    const ux = dx / len;
    const uy = dy / len;
    return {
      className: 'dev-pump',
      title: bits(`泵`, [['pumpHead', p.pumpHead], ['pumpRate', p.pumpRate],
        ['shutoff', p.pumpShutoffHead], ['stages', p.pumpStages],
        ['speed', p.pumpSpeed], ['gasFrac', p.pumpGasFraction],
        ['intake', p.pumpIntakePressure]]),
      commands: [
        el('circle', { cx: mx, cy: my, r: 9 }),
        el('polygon', {
          points: `${mx + ux * 6},${my + uy * 6} ` +
            `${mx - ux * 4 - uy * 4},${my - uy * 4 + ux * 4} ` +
            `${mx - ux * 4 + uy * 4},${my - uy * 4 - ux * 4}`,
        }),
      ],
    };
  }
  // ---- E4: five new device families -------------------------------------
  if (p.jetNozzleArea) {
    return {
      className: 'dev-jetpump',
      title: bits('射流泵', [['An', p.jetNozzleArea], ['At', p.jetThroatArea],
        ['motive', p.jetMotiveRate], ['pd', p.jetDischargePressure]]),
      commands: [
        el('polygon', { points: `${mx - 13},${my - 5} ${mx - 13},${my + 5} ${mx - 3},${my}` }),
        el('rect', { x: mx - 3, y: my - 4, width: 11, height: 8 }),
        el('path', {
          d: `M ${mx + 8},${my - 4} L ${mx + 14},${my - 8} ` +
             `M ${mx + 8},${my + 4} L ${mx + 14},${my + 8}`,
        }),
      ],
    };
  }
  if (p.pcpCavityVolume) {
    return {
      className: 'dev-pcp',
      title: bits('螺杆泵 PCP', [['cav', p.pcpCavityVolume], ['rpm', p.pcpRpm],
        ['slip', p.pcpSlip], ['dp', p.pcpPressureRise]]),
      commands: [
        el('rect', { x: mx - 12, y: my - 7, width: 24, height: 14, rx: 6 }),
        el('path', {
          d: `M ${mx - 8},${my} Q ${mx - 4},${my - 7} ${mx},${my} ` +
             `T ${mx + 8},${my}`,
        }),
      ],
    };
  }
  if (p.pglGasVolumePerCycle) {
    return {
      className: 'dev-pgl',
      title: bits('柱塞气举', [['vol', p.pglGasVolumePerCycle],
        ['T', p.pglCyclePeriod], ['w', p.pglOpenWindow],
        ['depth', p.pglReleaseDepth], ['dome', p.pglDomePressure]]),
      commands: [
        el('rect', { x: mx - 6, y: my - 11, width: 12, height: 22 }),
        el('rect', { x: mx - 5, y: my, width: 10, height: 5 }),
        el('circle', { cx: mx, cy: my + 8, r: 2 }),
        el('circle', { cx: mx - 10, cy: my + 5, r: 1.6 }),
        el('circle', { cx: mx + 10, cy: my - 4, r: 1.6 }),
      ],
    };
  }
  if (p.sepFeedRate) {
    return {
      className: 'dev-separator',
      title: bits('分离器', [['feed', p.sepFeedRate], ['p', p.sepPressure],
        ['T', p.sepTemperature], ['eff', p.sepEfficiency]]),
      commands: [
        el('rect', { x: mx - 12, y: my - 8, width: 24, height: 16, rx: 8 }),
        el('line', { x1: mx - 18, y1: my, x2: mx - 12, y2: my }),
        el('line', { x1: mx + 12, y1: my - 4, x2: mx + 18, y2: my - 4 }),
        el('line', { x1: mx + 12, y1: my + 4, x2: mx + 18, y2: my + 4 }),
        el('line', { x1: mx, y1: my - 8, x2: mx, y2: my + 2 }),
      ],
    };
  }
  if (p.pressureRatio) {
    return {
      className: 'dev-compressor',
      title: bits('压缩机', [['PR', p.pressureRatio], ['PR0', p.shutoffRatio],
        ['rate', p.ratedRate], ['eta', p.polytropicEfficiency],
        ['kappa', p.kappa]]),
      commands: [
        el('circle', { cx: mx, cy: my, r: 9 }),
        el('polygon', {
          points: `${mx},${my} ${mx + 5},${my - 6} ${mx + 7},${my + 2}`,
        }),
        el('path', { d: `M ${mx + 9},${my} L ${mx + 15},${my} L ${mx + 12},${my - 3}` }),
      ],
    };
  }
  // ---- §5.281 油嘴三族 + 多相泵图 ----------------------------------------
  // 油嘴沿用 valve 的双三角对顶画法，但去掉阀杆线、加一条通过孔心的短横
  // （针阀意象）；API 油嘴在对顶内加一小圆点区分；两相油嘴在下方挂一条
  // 波纹（气液两相）。多相泵图沿用 pcp 的圆角方块但内画折线查表曲线。
  if (Number(p.chokeArea) > 0) {
    return {
      className: 'dev-choke',
      title: bits('油嘴', [['A', p.chokeArea], ['Cd', p.chokeCd],
        ['phase', CHOKE_PHASE_WORDS[Number(p.chokePhase) > 0 ? 1 : 0]],
        ['pup', p.chokePUp], ['pdn', p.chokePDn], ['rho', p.chokeRho]]),
      commands: [
        el('polygon', { points: `${mx - 7},${my - 7} ${mx - 7},${my + 7} ${mx},${my}` }),
        el('polygon', { points: `${mx + 7},${my - 7} ${mx + 7},${my + 7} ${mx},${my}` }),
        el('line', { x1: mx - 10, y1: my, x2: mx + 10, y2: my }),
      ],
    };
  }
  if (Number(p.apiChokeDiameter) > 0) {
    return {
      className: 'dev-apichoke',
      title: bits('API 油嘴', [['theory',
        API_CHOKE_THEORY_WORDS[Number(p.apiChokeTheory) > 0 ? 1 : 0]],
      ['phase', CHOKE_PHASE_WORDS[Number(p.apiChokeGas) > 0 ? 1 : 0]],
      ['d', p.apiChokeDiameter], ['pup', p.apiChokePUp],
      ['pdn', p.apiChokePDn], ['rho', p.apiChokeRho]]),
      commands: [
        el('polygon', { points: `${mx - 7},${my - 7} ${mx - 7},${my + 7} ${mx},${my}` }),
        el('polygon', { points: `${mx + 7},${my - 7} ${mx + 7},${my + 7} ${mx},${my}` }),
        el('circle', { cx: mx, cy: my, r: 2.2 }),
      ],
    };
  }
  if (Number(p.tpChokeDiameter) > 0) {
    return {
      className: 'dev-tpchoke',
      title: bits('两相油嘴', [['theory',
        TWO_PHASE_CHOKE_THEORY_WORDS[Math.max(0, Math.min(
          TWO_PHASE_CHOKE_THEORY_WORDS.length - 1,
          Math.round(Number(p.tpChokeTheory) || 0)))]],
      ['pup', p.tpChokePUp], ['d', p.tpChokeDiameter], ['GLR', p.tpChokeGlr]]),
      commands: [
        el('polygon', { points: `${mx - 7},${my - 7} ${mx - 7},${my + 7} ${mx},${my}` }),
        el('polygon', { points: `${mx + 7},${my - 7} ${mx + 7},${my + 7} ${mx},${my}` }),
        el('path', {
          d: `M ${mx - 9},${my + 10} Q ${mx - 4.5},${my + 6} ${mx},${my + 10} ` +
             `T ${mx + 9},${my + 10}`,
        }),
      ],
    };
  }
  if (Number(p.mpOperatingGvf) > 0 && normalizeNumList(p.mpGvfGrid)) {
    return {
      className: 'dev-mpumpmap',
      title: bits('多相泵图', [['gvf', p.mpOperatingGvf],
        ['fn', p.mpOperatingFn], ['nGvf',
          normalizeNumList(p.mpGvfGrid).split(' ').length],
        ['nFn', normalizeNumList(p.mpFnGrid).split(' ').length]]),
      commands: [
        el('rect', { x: mx - 12, y: my - 8, width: 24, height: 16, rx: 3 }),
        el('path', {
          d: `M ${mx - 8},${my + 5} L ${mx - 2},${my - 4} L ${mx + 3},${my + 1} ` +
             `L ${mx + 8},${my - 6}`,
        }),
      ],
    };
  }
  // ---- Increments 5/6/7: controller / leak / tracer ----------------------
  if (Number(p.controllerType)) {
    return {
      className: 'dev-controller',
      title: bits('PID 控制器', [['type', p.controllerType], ['Kp', p.controllerKp],
        ['Ki', p.controllerKi], ['Kd', p.controllerKd], ['sp', p.controllerSetpoint],
        ['mode', p.controllerMode]]),
      commands: [
        // the PID box, with a step-response curve sketched inside and the
        // setpoint tick on top (the label itself lives in the tooltip title)
        el('rect', { x: mx - 11, y: my - 8, width: 22, height: 16, rx: 2 }),
        el('path', {
          d: `M ${mx - 7},${my + 5} Q ${mx - 2},${my - 9} ${mx + 2},${my - 2} ` +
             `T ${mx + 7},${my - 3}`,
        }),
        el('line', { x1: mx - 11, y1: my - 2, x2: mx + 11, y2: my - 2 }),
      ],
    };
  }
  if (Number(p.leakDiameter)) {
    return {
      className: 'dev-leak',
      title: bits('泄漏点', [['d', p.leakDiameter], ['Cd', p.leakDischargeCoeff],
        ['on', p.leakOn]]),
      commands: [
        // the orifice on the bore, then the jet falling away from the line
        el('circle', { cx: mx, cy: my - 9, r: 2.2 }),
        el('line', { x1: mx, y1: my - 6, x2: mx, y2: my + 6 }),
        el('polygon', { points: `${mx - 4},${my + 4} ${mx + 4},${my + 4} ${mx},${my + 11}` }),
      ],
    };
  }
  if (p.tracerInjection) {
    return {
      className: 'dev-tracer',
      title: `示踪剂注入 ${p.name}: tracer=${p.tracerInjection}`,
      commands: [
        // syringe: plunger rod, barrel, needle
        el('line', { x1: mx - 12, y1: my - 4, x2: mx - 12, y2: my + 4 }),
        el('line', { x1: mx - 12, y1: my, x2: mx - 8, y2: my }),
        el('rect', { x: mx - 8, y: my - 3, width: 10, height: 6, rx: 1 }),
        el('line', { x1: mx + 2, y1: my, x2: mx + 10, y2: my }),
      ],
    };
  }
  // ---- Thermal pipe property (§5.144 / §5.188) --------------------------
  // LAST, after every device. A pipe is still a pipe when it exchanges heat:
  // the hatch says "this one has a wall model", while a pump / valve / PCP is
  // the thing the operator is actually pointing at, and the two can coexist on
  // one pipe. Only when nothing else claims the segment does the wall show.
  if (thermalDeclared(p)) {
    const insul = insulationDeclared(p);
    const model = Number(p.wallModel) || 0;
    const where = insul
      ? `层叠 n=${p.insulThickness.length}`
      : (Number(p.wallHeatTransfer) > 0 ? `U=${p.wallHeatTransfer}` : '仅焦汤');
    return {
      className: insul ? 'dev-thermal-insulated' : 'dev-thermal',
      title: `管壁传热 ${p.name}: ${where}` +
        `, ${model === WALL_MODEL.geothermal ? '地温剖面' : '定壁温'}` +
        (Number(p.jouleThomson) ? `, JT=${p.jouleThomson}` : '') +
        (p.jouleThomsonEos ? ', JT=EOS' : ''),
      commands: [
        // the wall band: a second line offset from the bore, the way a
        // sectional view shows the pipe wall
        el('line', { x1: ax, y1: ay - 10, x2: bx, y2: by - 10 }),
        // heat leaving the wall: three ticks pointing away from the bore
        el('path', {
          d: `M ${mx - 6},${my - 10} L ${mx - 8},${my - 16} ` +
             `M ${mx},${my - 10} L ${mx},${my - 17} ` +
             `M ${mx + 6},${my - 10} L ${mx + 8},${my - 16}`,
        }),
        ...(insul
          ? [el('line', { x1: ax, y1: ay - 15, x2: bx, y2: by - 15 })]
          : []),
      ],
    };
  }
  return null;
}
