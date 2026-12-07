/**
 * §5.403 (E6) — structured property panels for the per-pipe NESTED declaration blocks
 * the kernel already reads but the GUI only allowed through the raw dictionary
 * page: controllers{} / leak{} / heatExchanger{} / insulation{} / survey{} /
 * tracerInjection{}, plus the case-level tracers{} set that tracerInjection
 * writes into.
 *
 * Kernel read sites (src/1d/src/network.cpp, steady loader — the transient
 * march mirrors controllers/leak/tracers at its own lines and refuses the
 * pipe-level thermal keys outright):
 *   tracers            4850-4870  caseDict.getDict("tracers")
 *   heatExchanger      5258-5321  pd.getDict("heatExchanger")
 *   insulation         5370-5420  pd.getDict("insulation") + getScalarList
 *   controllers        5518-5862  pd.getDict("controllers"), 40-key whitelist
 *                                + the OLGA MODE / per-kind requirement wall
 *   leak               5869-5890  pd.getDict("leak") (on/diameter/Cd)
 *   tracerInjection    5902-5921  pd.getDict("tracerInjection"), keys are the
 *                                case's tracer NAMES (dynamic grammar)
 *   survey             6234-6290  pd.getDict("survey") md/inclination lists
 *
 * Unlike PIPE_BLOCKS (whose keys are read FLAT off the pipe dictionary, e.g.
 * `pd.has("correlation")`), every block here is a nested sub-dictionary
 * `pipeName { ... blockName { key value; ... } }`. This module therefore
 * upserts a whole sub-block inside the named pipe entry and preserves every
 * other statement of that entry byte-for-byte — including other nested blocks,
 * `(a b c)` scalar lists and comments. `splitEntryStatements` is the shared
 * brace/paren-aware splitter that makes that possible.
 *
 * Pure functions only: no DOM, no Tauri. `node --test` (gui.frontend) covers
 * key alignment with the kernel whitelist, round-trip through this parser and
 * every mirrored rejection message; the DOM layer (gui.dom) covers the panels.
 */

// ---------------------------------------------------------------------------
// Statement-aware splitting of a pipe-entry body.
// ---------------------------------------------------------------------------

/**
 * Split the inside of `pipeName { ... }` into top-level statements. A `;` only
 * ends a statement at brace/paren depth 0; a nested block (`controllers { ... }`)
 * is ONE statement and its inner text is never touched here. Comments stay
 * attached to the statement they belong to.
 * @returns {Array<{text:string, name:string, kind:'kv'|'block'}>}
 */
export function splitEntryStatements(body) {
  const out = [];
  let start = 0;
  let depth = 0;
  let i = 0;
  const push = (stop) => {
    const trimmed = body.slice(start, stop + 1).trim();
    start = stop + 1;
    if (trimmed && trimmed !== ';') out.push(statementOf(trimmed));
  };
  while (i < body.length) {
    const ch = body[i];
    if (ch === '/' && body[i + 1] === '/') {
      const eol = body.indexOf('\n', i);
      i = eol < 0 ? body.length : eol;
      continue;
    }
    if (ch === '#') {
      const eol = body.indexOf('\n', i);
      i = eol < 0 ? body.length : eol;
      continue;
    }
    if (ch === '{' || ch === '(') depth += 1;
    else if (ch === '}' || ch === ')') depth -= 1;
    // A `;` ends a scalar statement at depth 0. A nested block ends at its own
    // closing brace (optionally followed by a `;`), never at an inner `;`.
    if (depth === 0 && (ch === ';' || ch === '}')) {
      let stop = i;
      if (ch === '}') {
        let j = i + 1;
        while (j < body.length && /\s/.test(body[j])) j += 1;
        if (body[j] === ';') stop = j;
      }
      push(stop);
      i = stop + 1;
      continue;
    }
    i += 1;
  }
  push(body.length - 1);
  return out;
}

function statementOf(text) {
  const code = text.replace(/\/\/.*$/gm, '').replace(/#.*$/gm, '').trim();
  const m = /^(\w+)/.exec(code);
  const name = m ? m[1] : '';
  const kind = /\{/.test(code) ? 'block' : 'kv';
  return { text, name, kind };
}

/** Statement name -> raw statement text (first wins). */
function statementMap(statements) {
  const map = new Map();
  for (const s of statements) if (s.name && !map.has(s.name)) map.set(s.name, s);
  return map;
}

// ---------------------------------------------------------------------------
// Locating `pipes { <name> { ... } }` (shared grammar with dictBlocks.js).
// ---------------------------------------------------------------------------

function braceEnd(text, open) {
  let depth = 0;
  for (let i = open; i < text.length; i += 1) {
    const ch = text[i];
    if (ch === '/' && text[i + 1] === '/') {
      const eol = text.indexOf('\n', i);
      i = eol < 0 ? text.length : eol;
      continue;
    }
    if (ch === '{') depth += 1;
    else if (ch === '}' && (depth -= 1) === 0) return i;
  }
  return -1;
}

function sectionSpan(text, name) {
  const m = new RegExp(`\\b${name}\\s*\\{`).exec(text);
  if (!m) return null;
  const open = m.index + m[0].length - 1;
  const end = braceEnd(text, open);
  if (end < 0) return null;
  return { body: text.slice(open + 1, end), start: open + 1, end, opener: m.index };
}

/** Locate one named pipe entry inside `pipes {}`; null when absent. */
export function pipeEntrySpan(caseText, pipeName) {
  const pipes = sectionSpan(caseText, 'pipes');
  if (!pipes) return null;
  const m = new RegExp(`\\b${pipeName}\\s*\\{`).exec(pipes.body);
  if (!m) return null;
  const open = pipes.start + m.index + m[0].length - 1;
  const end = braceEnd(caseText, open);
  if (end < 0) return null;
  return { body: caseText.slice(open + 1, end), start: open + 1, end,
    opener: pipes.start + m.index };
}

/** Flat scalars/words of a pipe entry (nested blocks are skipped). */
export function pipeEntryFlatKv(caseText, pipeName) {
  const entry = pipeEntrySpan(caseText, pipeName);
  if (!entry) return null;
  const kv = {};
  for (const s of splitEntryStatements(entry.body)) {
    if (s.kind !== 'kv') continue;
    const parts = s.text.replace(/\/\/.*$/gm, '').replace(/#.*$/gm, '')
      .replace(/;$/, '').trim().split(/\s+/);
    if (parts.length >= 2) kv[parts[0]] = parts.slice(1).join(' ');
  }
  return kv;
}

// ---------------------------------------------------------------------------
// Field kinds.
//   num   finite scalar                     -> `key 1.5;`
//   word  bare token from `options`        -> `key pid;`
//   bool  numeric switch (kernel reads it  -> `key 1;` / `key 0;`
//         with getScalarOr != 0, e.g. leak.on)
//   list  scalar list                      -> `key (0.03 0.02);`
//   words bare-token list                  -> `key (T1 T2);`
// `required` blocks emission; `group` only drives panel layout.
// ---------------------------------------------------------------------------

const CONTROLLER_TYPES = ['pid', 'esd', 'psv', 'cascade', 'selector', 'scaler',
  'switch', 'algebraic', 'override', 'asc', 'manual', 'table', 'std',
  'linearcombination'];
// network.cpp:5723-5728 isControllerFunctionWord's operator list.
const CONTROLLER_FUNCTIONS = ['add', 'sub', 'mul', 'div', 'pow', 'mod', 'gt',
  'lt', 'ge', 'le', 'eq', 'neq', 'sqrt', 'abs', 'exp', 'ln', 'log10', 'cos',
  'sin', 'tan', 'acos', 'asin', 'atan', 'sgn', 'ceil', 'floor'];

function num(v) { return Number(String(v).trim()); }
function isList(v) { return Array.isArray(v); }
function listOf(v) {
  if (isList(v)) return v;
  const s = String(v == null ? '' : v).trim();
  if (!s) return [];
  return s.replace(/^\(|\)$/g, '').split(/[\s,]+/).filter(Boolean);
}

/**
 * 内核把 leak 的开关读成 `getScalarOr("on", 0.0) != 0.0`（network.cpp:5876），
 * 所以「非零即开」，任何非零数字都算开。这里把界面上的词形（true/on/yes）归一
 * 到 1/0，数字原样保留（`on 0.6` 与 `on 1` 对内核等价，但不必改写用户的写法）。
 * 返回 null 表示既不是数字也不是合法开关词。
 */
function boolValue(raw) {
  const s = String(raw == null ? '' : raw).trim();
  if (!s) return null;
  const low = s.toLowerCase();
  if (low === 'true' || low === 'yes' || low === 'on') return 1;
  if (low === 'false' || low === 'no' || low === 'off') return 0;
  const n = Number(s);
  if (!Number.isFinite(n)) return null;
  return n !== 0 ? 1 : 0;
}

/** 渲染成字典文本时的开关键值：数字原样，词形归一 1/0。 */
function boolText(raw) {
  const s = String(raw == null ? '' : raw).trim();
  const v = boolValue(s);
  if (v === null) throw new Error(`开关值 '${s}' 既不是数字也不是 true/false/on/off/yes/no`);
  return Number.isFinite(Number(s)) ? s : String(v);
}

export const SUB_BLOCKS = {
  controllers: {
    label: '控制器（controllers{}，瞬态生效）',
    note: '稳态求解器忽略其语义但拥有语法：同一套键在稳态算例里逐位不变。',
    // 白名单与 network.cpp:5521-5544 的 cd.keys() 拒绝分支逐条一致。
    keys: ['type', 'kp', 'ki', 'kd', 'setpoint', 'mode', 'bias', 'minSignal',
      'maxSignal', 'maxChange', 'openingTime', 'closingTime', 'manualOutput',
      'openMode', 'delay', 'reset', 'secondary', 'minSetpoint', 'maxSetpoint',
      'highFrom', 'lowFrom', 'initialController', 'lowLimit', 'highLimit',
      'function', 'input', 'measure', 'pmcas', 'selectionMode', 'amp1', 'amp2',
      'normRange', 'rangeCheck', 'tableX', 'tableY', 'rhoSurface', 'outputUnit',
      'coefficients'],
    fields: [
      { key: 'type', kind: 'word', required: true, group: 'basic',
        options: CONTROLLER_TYPES,
        hint: '类型（OLGA 家族 14 类）；内核按字拒绝未知词' },
      { key: 'setpoint', kind: 'num', group: 'basic',
        hint: '设定值；psv 必须 >0，switch 必须声明' },
      { key: 'mode', kind: 'num', group: 'basic',
        hint: 'OLGA MODE 整数 1..5（Auto/Manual/外部信号/外部设定/冻结）' },
      { key: 'kp', kind: 'num', group: 'pid', hint: '比例增益 ≥0' },
      { key: 'ki', kind: 'num', group: 'pid', hint: '积分增益 ≥0' },
      { key: 'kd', kind: 'num', group: 'pid', hint: '微分增益 ≥0' },
      { key: 'bias', kind: 'num', group: 'pid', hint: '输出偏置（keyinfo 扩展）' },
      { key: 'minSignal', kind: 'num', group: 'limit', hint: '输出下限，须 < maxSignal' },
      { key: 'maxSignal', kind: 'num', group: 'limit', hint: '输出上限（默认 1）' },
      { key: 'maxChange', kind: 'num', group: 'limit', hint: '每秒最大输出变化 >0（默认 0.2）' },
      { key: 'openingTime', kind: 'num', group: 'limit', hint: '开行程时间 >0 s（默认 10）' },
      { key: 'closingTime', kind: 'num', group: 'limit', hint: '关行程时间 >0 s（默认 10）' },
      { key: 'openMode', kind: 'word', group: 'limit', options: ['above', 'below'],
        hint: '作用方向（默认 above）' },
      { key: 'manualOutput', kind: 'num', group: 'limit',
        hint: '手动输出；type manual 时必须声明' },
      { key: 'delay', kind: 'num', group: 'esd', hint: '触发延时 ≥0 s（不可为负）' },
      { key: 'reset', kind: 'num', group: 'esd', hint: '复位阈值' },
      { key: 'secondary', kind: 'word', group: 'signal',
        hint: '串级副回路对象；type cascade 时必须声明' },
      { key: 'minSetpoint', kind: 'num', group: 'signal', hint: '设定值钳位下限' },
      { key: 'maxSetpoint', kind: 'num', group: 'signal', hint: '设定值钳位上限，须 > minSetpoint' },
      { key: 'highFrom', kind: 'word', group: 'signal',
        hint: '高侧子控制器名；selector/override 必填' },
      { key: 'lowFrom', kind: 'word', group: 'signal',
        hint: '低侧子控制器名；selector/override 必填' },
      { key: 'initialController', kind: 'word', group: 'signal', options: ['high', 'low'],
        hint: '初始选中的支路（默认 high）' },
      { key: 'lowLimit', kind: 'num', group: 'signal', hint: '输入量程下限；scaler 必填' },
      { key: 'highLimit', kind: 'num', group: 'signal', hint: '输入量程上限；scaler 必填且须 > lowLimit' },
      { key: 'function', kind: 'word', group: 'signal', options: CONTROLLER_FUNCTIONS,
        hint: '代数运算子；type algebraic 必填' },
      { key: 'input', kind: 'word', group: 'signal', hint: '代数运算第一输入' },
      { key: 'measure', kind: 'word', group: 'signal', options: ['pressure', 'flow'],
        hint: '测量仪表（默认 asc/std 为 flow，其余 pressure）' },
      { key: 'pmcas', kind: 'num', group: 'signal',
        hint: '滑动平均窗口（整数 ≥1；1=仅当前值）' },
      { key: 'selectionMode', kind: 'word', group: 'kind', options: ['low', 'high'],
        hint: 'override 仲裁方向（默认 low）' },
      { key: 'amp1', kind: 'num', group: 'kind', hint: 'asc 正偏差放大 ≥0' },
      { key: 'amp2', kind: 'num', group: 'kind', hint: 'asc 负偏差放大 ≥0' },
      { key: 'normRange', kind: 'num', group: 'kind', hint: 'asc 归一化量程 ≥0（0=原始误差）' },
      { key: 'rangeCheck', kind: 'word', group: 'kind', options: ['off', 'on'],
        hint: 'manual 输出限幅开关（默认 off）' },
      { key: 'tableX', kind: 'list', group: 'kind',
        hint: 'table 的 x 列：≥2 个且严格递增' },
      { key: 'tableY', kind: 'list', group: 'kind',
        hint: 'table 的 y 列：与 tableX 等长' },
      { key: 'rhoSurface', kind: 'num', group: 'kind', hint: 'std 标况密度 >0' },
      { key: 'outputUnit', kind: 'word', group: 'kind',
        options: ['Sm3/s', 'Sm3/h', 'Sm3/d'], hint: 'std 输出单位（默认 Sm3/s）' },
      { key: 'coefficients', kind: 'list', group: 'kind',
        hint: 'linearcombination 权重：1..3 个' },
    ],
    check: (v) => {
      const ct = String(v.type || '').trim();
      if (!ct) return 'controllers 需要声明 type';
      if (!CONTROLLER_TYPES.includes(ct)) {
        return `controllers type '${ct}': the family is ${CONTROLLER_TYPES.join(', ')}`;
      }
      const mode = v.mode === undefined ? 1 : num(v.mode);
      if (v.mode !== undefined && mode !== Math.floor(mode)) {
        return 'controllers mode 必须是整数 1..5（OLGA MODE 枚举）';
      }
      if (!(mode >= 1 && mode <= 5)) return `controller mode ${mode} is outside 1..5`;
      const kp = v.kp === undefined ? 0 : num(v.kp);
      const ki = v.ki === undefined ? 0 : num(v.ki);
      const kd = v.kd === undefined ? 0 : num(v.kd);
      if (kp < 0 || ki < 0 || kd < 0) return 'controller gain 不可为负（PID 增益是非负数）';
      const sp = v.setpoint === undefined ? 0 : num(v.setpoint);
      const minS = v.minSignal === undefined ? 0 : num(v.minSignal);
      const maxS = v.maxSignal === undefined ? 1 : num(v.maxSignal);
      if (!(maxS > minS)) return 'controllers maxSignal 必须高于 minSignal（输出钳位需要有序区间）';
      const openT = v.openingTime === undefined ? 10 : num(v.openingTime);
      const closeT = v.closingTime === undefined ? 10 : num(v.closingTime);
      if (!(openT > 0) || !(closeT > 0)) return 'controllers travel time 必须为正（开/关行程秒数会被除）';
      const maxCh = v.maxChange === undefined ? 0.2 : num(v.maxChange);
      if (!(maxCh > 0)) return 'controllers maxChange 必须为正（执行机构每秒输出变化）';
      if (v.openMode !== undefined && !['above', 'below'].includes(String(v.openMode).trim())) {
        return 'controllers openMode 只能 above/below';
      }
      if (v.delay !== undefined && !(num(v.delay) >= 0)) return 'controllers delay 不可为负（触发延时不能倒着走）';
      if (v.pmcas !== undefined) {
        const w = num(v.pmcas);
        if (!Number.isFinite(w) || Math.floor(w) !== w) return 'controllers pmcas 必须是整数样本数';
        if (w < 1) return `controllers pmcas window of ${w}: the moving average needs at least one sample`;
      }
      if (v.measure !== undefined && !['pressure', 'flow'].includes(String(v.measure).trim())) {
        return 'controllers measure 只能 pressure/flow';
      }
      if (v.initialController !== undefined
          && !['high', 'low'].includes(String(v.initialController).trim())) {
        return 'controllers initialController 只能 high/low';
      }
      if (v.selectionMode !== undefined && !['low', 'high'].includes(String(v.selectionMode).trim())) {
        return 'controllers selectionMode 只能 low/high';
      }
      if (v.rangeCheck !== undefined && !['off', 'on'].includes(String(v.rangeCheck).trim())) {
        return 'controllers rangeCheck 只能 off/on';
      }
      if (v.outputUnit !== undefined
          && !['Sm3/s', 'Sm3/h', 'Sm3/d'].includes(String(v.outputUnit).trim())) {
        return 'controllers outputUnit 只能 Sm3/s / Sm3/h / Sm3/d';
      }
      if (v.function !== undefined && !CONTROLLER_FUNCTIONS.includes(String(v.function).trim())) {
        return `controllers function '${v.function}' 不在算子表内：${CONTROLLER_FUNCTIONS.join(', ')}`;
      }
      const gainless = !(kp > 0) && !(ki > 0) && !(kd > 0);
      if (ct === 'pid' && gainless) return 'pid 没有任何正增益：它乘不出可作用于阀的输出';
      if (ct === 'psv' && !(sp > 0)) return 'psv 需要正的 setpoint（泄放阈值是阀开启的压力）';
      if (ct === 'switch' && v.setpoint === undefined) return 'switch 必须声明 setpoint：比较器没有可比较的量';
      if (ct === 'cascade') {
        if (!String(v.secondary || '').trim()) return 'cascade 必须声明 secondary（它驱动另一个 PID 的设定端）';
        if (gainless) return 'cascade 没有任何正增益：它的主回路算不出东西';
        const lo = v.minSetpoint === undefined ? 0 : num(v.minSetpoint);
        const hi = v.maxSetpoint === undefined ? 0 : num(v.maxSetpoint);
        if ((v.minSetpoint !== undefined || v.maxSetpoint !== undefined) && !(hi > lo)) {
          return 'cascade maxSetpoint 必须高于 minSetpoint（设定钳位需要有序区间）';
        }
      }
      if (ct === 'selector') {
        if (!String(v.highFrom || '').trim() || !String(v.lowFrom || '').trim()) {
          return 'selector 必须同时声明 highFrom 与 lowFrom（两个子控制器端）';
        }
        const lo = v.lowLimit === undefined ? null : num(v.lowLimit);
        const hi = v.highLimit === undefined ? null : num(v.highLimit);
        if (lo !== null && hi !== null && !(hi > lo)) {
          return 'selector highLimit 必须高于 lowLimit（切换区间必须有序）';
        }
      }
      if (ct === 'override') {
        if (!['low', 'high'].includes(String(v.selectionMode || 'low'))) {
          return 'override selectionMode 只能 low/high';
        }
        if (!String(v.highFrom || '').trim() || !String(v.lowFrom || '').trim()) {
          return 'override 必须同时声明 highFrom 与 lowFrom（两个子控制器端）';
        }
      }
      if (ct === 'scaler') {
        if (v.lowLimit === undefined || v.highLimit === undefined) {
          return 'scaler 必须声明 lowLimit 与 highLimit（它们就是量程）';
        }
        if (!(num(v.highLimit) > num(v.lowLimit))) {
          return 'scaler highLimit 必须高于 lowLimit（量程会除以零或负）';
        }
      }
      if (ct === 'algebraic') {
        if (!String(v.function || '').trim()) return 'algebraic 必须声明 function（VARIABLEFUNCTION 算子就是模型）';
      }
      if (ct === 'asc') {
        const a1 = v.amp1 === undefined ? 0 : num(v.amp1);
        const a2 = v.amp2 === undefined ? 0 : num(v.amp2);
        if (a1 < 0 || a2 < 0) return 'asc 的 amp1/amp2 是非负比例增益，不可为负';
        if (!(a1 > 0) && !(a2 > 0)) return 'asc 没有任何正放大：双斜率比例乘不出东西';
        if (v.normRange !== undefined && !(num(v.normRange) >= 0)) return 'asc normRange 不可为负';
      }
      if (ct === 'manual') {
        if (v.manualOutput === undefined) return 'manual 必须声明 manualOutput（给定信号就是整个规律）';
      }
      if (ct === 'table') {
        const xs = listOf(v.tableX).map(num);
        const ys = listOf(v.tableY).map(num);
        if (xs.length < 2 || ys.length < 2) return 'table 每列至少 2 个节点（直线是最小的表）';
        if (xs.length !== ys.length) return 'tableX 与 tableY 长度不等（表按节点逐对配对）';
        for (let i = 1; i < xs.length; i += 1) {
          if (!(xs[i] > xs[i - 1])) return `tableX 在节点 ${i} 不严格递增（插值沿 x 列单向行走）`;
        }
        if (xs.some((x) => !Number.isFinite(x)) || ys.some((y) => !Number.isFinite(y))) {
          return 'table 的 tableX/tableY 必须是有限数值';
        }
      }
      if (ct === 'std') {
        if (!(num(v.rhoSurface || 0) > 0)) return 'std 需要正的 rhoSurface（标况流量按 rho/rhoSurface 换算）';
        if (v.measure !== undefined && String(v.measure).trim() !== 'flow') {
          return 'std 的 measure 不能是 pressure：标况控制器的仪表就是流量';
        }
        if (gainless) return 'std 没有任何正增益：流量回路算不出东西';
      }
      if (ct === 'linearcombination') {
        const c = listOf(v.coefficients);
        if (c.length === 0) return 'linearcombination 必须声明 coefficients（加权和就是模型）';
        if (c.length > 3) return `linearcombination coefficients 有 ${c.length} 项：内核只接三个输入（自有 measure、highFrom、lowFrom）`;
        if (c.some((x) => !Number.isFinite(num(x)))) return 'linearcombination coefficients 必须是有限数值';
        if (!String(v.highFrom || '').trim() && !String(v.lowFrom || '').trim() && c.length < 2) {
          return 'linearcombination 要给子控制器信号加权却没命名输入：请声明 highFrom / lowFrom';
        }
      }
      return null;
    },
  },

  leak: {
    label: '泄漏孔板（leak{}）',
    keys: ['on', 'diameter', 'Cd'],
    fields: [
      { key: 'on', kind: 'bool', group: 'basic',
        hint: '开关（内核按非零判开）；开时必须正的 diameter 与 Cd ∈ (0,1]' },
      { key: 'diameter', kind: 'num', group: 'basic', hint: '孔径 (m)，>0' },
      { key: 'Cd', kind: 'num', group: 'basic', hint: '流量系数，默认 0.6，须在 (0,1]' },
    ],
    check: (v) => {
      if (v.on !== undefined && boolValue(v.on) === null) {
        return `leak on '${v.on}' 既不是数字也不是合法开关词（内核按 getScalarOr("on") 非零判开）`;
      }
      const on = v.on !== undefined && boolValue(v.on) === 1;
      if (!on) {
        if (v.diameter !== undefined || v.Cd !== undefined) {
          return 'leak 关闭（on 0）时不得声明 diameter / Cd：这两个值没人读';
        }
        return null;
      }
      if (!(num(v.diameter || 0) > 0)) return 'leak 开启但 diameter 不为正：孔就是有孔径';
      const cd = v.Cd === undefined ? 0.6 : num(v.Cd);
      if (!(cd > 0 && cd <= 1)) return 'leak Cd 必须在 (0,1]：它是实际/理想孔板流量之比';
      return null;
    },
  },

  heatExchanger: {
    label: '换热器卡（heatExchanger{}，仅稳态）',
    note: '瞬态内核没有管段温度场：transient.cpp:3540-3547 对任何管级热键（含 heatExchanger）直接 fatal。',
    keys: ['label', 'type', 'capacity', 'temperature', 'setpoint', 'position',
      'absPosition', 'section', 'time'],
    fields: [
      { key: 'type', kind: 'word', group: 'basic', options: ['setpoint', 'controlled'],
        hint: 'setpoint=定出口温度，controlled=定热负荷（默认 setpoint）' },
      { key: 'capacity', kind: 'num', group: 'basic',
        hint: '热负荷 (W，可负=冷却)；controlled 时必须非零' },
      { key: 'temperature', kind: 'num', group: 'basic',
        hint: '目标出口温度 (°C，内核自加 273.15)；setpoint 型必填' },
      { key: 'label', kind: 'word', group: 'basic', hint: '卡片标签（仅显示）' },
      { key: 'position', kind: 'num', group: 'where',
        hint: '沿管位置占比 [0,1]（默认按管长取出口）' },
      { key: 'absPosition', kind: 'num', group: 'where', hint: '沿管位置 (m)，须在 [0, length]' },
      { key: 'section', kind: 'num', group: 'where',
        hint: '24 段离散位置（arc=(section−0.5)·length/24）' },
    ],
    check: (v, ctx) => {
      const ht = String(v.type || 'setpoint').trim();
      if (!['setpoint', 'controlled'].includes(ht)) {
        return `heatExchanger type '${ht}'：家族只有 setpoint 或 controlled`;
      }
      const cap = v.capacity === undefined ? 0 : num(v.capacity);
      if (ht === 'controlled' && cap === 0) {
        return 'heatExchanger controlled 但 capacity 为 0：定负荷卡没有负荷，请给正的 W 或改用 setpoint';
      }
      if (v.time !== undefined) {
        return 'heatExchanger 声明了 time 序列：稳态温度推进没有时间轴，请给单个 temperature (°C)';
      }
      if (ht === 'setpoint' && v.temperature === undefined && v.setpoint === undefined) {
        return 'heatExchanger setpoint 卡没有温度：请给目标出口温度 (°C)';
      }
      if (v.temperature !== undefined && !Number.isFinite(num(v.temperature))) {
        return 'heatExchanger temperature 必须是有限数值 (°C)';
      }
      // arc 区间守卫需要管长：length 取本管段声明（network.cpp:5308-5311）。
      const len = ctx && ctx.length !== undefined ? Number(ctx.length) : NaN;
      let arc = null;
      if (v.absPosition !== undefined) arc = num(v.absPosition);
      else if (v.position !== undefined && Number.isFinite(len)) arc = num(v.position) * len;
      else if (v.section !== undefined && Number.isFinite(len)) arc = (num(v.section) - 0.5) * len / 24;
      if (arc !== null && !Number.isFinite(arc)) return 'heatExchanger 位置必须是有限数值';
      if (arc !== null && Number.isFinite(len) && !(arc >= 0 && arc <= len)) {
        return `heatExchanger position ${arc} m 落在管外 [0, ${len}] m`;
      }
      if (Number.isFinite(len) === false && (v.position !== undefined || v.section !== undefined)) {
        return 'heatExchanger 用 position/section 需要管段先声明 length（内核按 length 换算弧长）';
      }
      return null;
    },
    // 兄弟扁平键依赖：network.cpp:5313-5318 要求 heatCapacity > 0。
    dependency: (flat) => (Number(flat && flat.heatCapacity) > 0 ? null
      : 'heatExchanger 需要同管段声明正的 heatCapacity：duty 通过 m·c_p·dT = Q 记账，否则瓦特换不成温度台阶（内核 fatal）。'),
  },

  insulation: {
    label: '多层保温壳（insulation{}）',
    keys: ['innerRadius', 'thickness', 'conductivity', 'outerCoefficient'],
    fields: [
      { key: 'innerRadius', kind: 'num', required: true, group: 'basic',
        hint: '内半径 (m)，>0，层从此起算' },
      { key: 'thickness', kind: 'list', required: true, group: 'basic',
        hint: '各层厚度 (m) 列表，每项 >0' },
      { key: 'conductivity', kind: 'list', required: true, group: 'basic',
        hint: '各层导热系数 (W/m·K) 列表，与 thickness 等长且每项 >0' },
      { key: 'outerCoefficient', kind: 'num', group: 'basic',
        hint: '外膜换热系数 (W/m²·K)，≥0，缺省不计外膜' },
    ],
    check: (v) => {
      if (!(num(v.innerRadius || 0) > 0)) return 'insulation 需要正的 innerRadius：层栈从该半径径向起算';
      const t = listOf(v.thickness).map(num);
      const k = listOf(v.conductivity).map(num);
      if (t.length === 0 || k.length === 0) return 'insulation 需要 thickness 与 conductivity 两份列表';
      if (t.length !== k.length) {
        return `insulation 每个厚度需要一个导热系数（得到 ${t.length} / ${k.length}）`;
      }
      if (t.some((d) => !Number.isFinite(d))) return 'insulation thickness 必须是有限数值';
      if (k.some((d) => !Number.isFinite(d))) return 'insulation conductivity 必须是有限数值';
      for (const d of t) if (!(d > 0)) return 'insulation thickness 必须为正：零厚度不成层';
      for (const d of k) if (!(d > 0)) return 'insulation conductivity 必须为正';
      if (v.outerCoefficient !== undefined && !(num(v.outerCoefficient) >= 0)) {
        return 'insulation outerCoefficient 不可为负：膜系数要么为正要么不声明';
      }
      return null;
    },
    // 层栈算出 wallHeatTransfer 之后，稳态温度推进走「有壁面换热」分支，
    // network.cpp:5480-5497 要求壁温基准：wallModel constant 必须给 wallTemperature，
    // wallModel geothermal 必须给 surfaceTemperature（二者互斥，4.6 节实测）。
    dependency: (flat) => {
      const f = flat || {};
      const geo = String(f.wallModel || '').trim().toLowerCase() === 'geothermal';
      // 内核按 wallModel 分两支，且两支的键互斥（5480-5497）。
      if (!geo && f.wallTemperature !== undefined) return null;
      if (geo && f.surfaceTemperature !== undefined && f.wallTemperature === undefined) return null;
      return 'insulation 的层栈会把 wallHeatTransfer 算出来，内核 5485 起就要求同管段给出壁温基准：'
        + 'wallModel constant（缺省）需要 wallTemperature，wallModel geothermal 需要 surfaceTemperature；'
        + '否则这条管 Thermal march 直接 fatal。';
    },
    // network.cpp:5416-5420：层栈自己算出 wallHeatTransfer。
    conflict: ['wallHeatTransfer', 'wallHeatTransferSegments'],
    conflictNote: 'insulation 与 wallHeatTransfer / wallHeatTransferSegments 互斥：层栈已把系数算出来，再声明一个就没人读了（内核 fatal）。',
  },

  survey: {
    label: '测斜轨迹（survey{}）',
    keys: ['md', 'inclination'],
    fields: [
      { key: 'md', kind: 'list', required: true, group: 'basic',
        hint: '测深 (m) 列表：首站 0、严格递增、末站等于管长' },
      { key: 'inclination', kind: 'list', required: true, group: 'basic',
        hint: '各站倾角 (°，自水平起) 列表：与 md 等长，∈[−90,90]' },
    ],
    check: (v, ctx) => {
      const md = listOf(v.md).map(num);
      const inc = listOf(v.inclination).map(num);
      if (md.some((x) => !Number.isFinite(x)) || inc.some((x) => !Number.isFinite(x))) {
        return 'survey 的 md / inclination 必须是有限数值';
      }
      if (md.length < 2 || inc.length < 2) return 'survey 至少需要两个测站：一个站给不出弧段';
      if (md.length !== inc.length) {
        return `survey 有 ${md.length} 个测深但 ${inc.length} 个倾角：每个测站一个角度`;
      }
      if (!(Math.abs(md[0]) <= 1e-12)) return `survey 起点 md 为 ${md[0]} m：本管段的测斜必须从 0 开始`;
      const len = ctx && ctx.length !== undefined ? Number(ctx.length) : NaN;
      if (Number.isFinite(len)) {
        if (Math.abs(md[md.length - 1] - len) > 1e-9 * Math.max(Math.abs(len), 1)) {
          return `survey 终点 md 为 ${md[md.length - 1]} m，但管长是 ${len} m：测斜铺的是本管段自己的弧`;
        }
      }
      for (let i = 1; i < md.length; i += 1) {
        if (!(md[i] > md[i - 1])) {
          return `survey md 在测站 ${i} 不单调（${md[i - 1]} -> ${md[i]} m）：测深只增`;
        }
      }
      for (const a of inc) {
        if (!(a >= -90 && a <= 90)) return `survey inclination ${a}° 超出 [−90, 90]：它是相对水平的角度`;
      }
      return null;
    },
    // network.cpp:6272-6290 的兄弟键依赖（内核 fatal），前端提前提示。
    conflict: ['slugPrediction'],
    conflictNote: 'survey 与 slugPrediction 轨迹互斥：同一段弧的两份声明，而轨迹语法本身已带倾角（内核 fatal）。声明 elevation 时其值还必须与测斜积分一致。',
  },

  tracerInjection: {
    label: '示踪剂注入（tracerInjection{}）',
    note: '键名就是算例 tracers{} 里的物种名，槽位顺序由 names 列表决定。',
    dynamic: 'tracerNames',
    fields: [],   // 动态：每个示踪剂名一个 num 字段
    check: (v, ctx) => {
      const names = (ctx && ctx.tracerNames) || [];
      if (names.length === 0) {
        return 'tracerInjection 需要先声明算例级 tracers{ count N; names (...) }：注入的物种没有槽位可落（内核 fatal）';
      }
      const keys = Object.keys(v).filter((k) => v[k] !== undefined && String(v[k]) !== '');
      for (const k of keys) {
        if (!names.includes(k)) {
          return `tracerInjection 命名 '${k}' 不在算例 tracers{} 集合里（内核 fatal）`;
        }
        if (!(num(v[k]) >= 0)) return `示踪剂 ${k} 注入浓度为负：浓度是非负份额`;
      }
      if (keys.length === 0) return 'tracerInjection 至少要给一个物种声明浓度';
      return null;
    },
  },
};

export const SUB_BLOCK_NAMES = Object.keys(SUB_BLOCKS);

/** 顶层 tracers{} 的 schema（network.cpp:4850-4870）。 */
export const TRACERS_SPEC = {
  label: '示踪剂集合（tracers{}，算例级）',
  keys: ['count', 'names'],
  fields: [
    { key: 'count', kind: 'num', required: true, group: 'basic',
      hint: '物种数，整数 ≥0，必须等于 names 个数' },
    { key: 'names', kind: 'words', required: true, group: 'basic',
      hint: '物种名列表，如 (T1 T2)，每项一个槽位' },
  ],
  check: (v) => {
    const names = listOf(v.names);
    const c = v.count === undefined ? NaN : num(v.count);
    if (!Number.isFinite(c) || Math.floor(c) !== c) return 'tracers count 必须是整数';
    if (c < 0) return 'tracers count 为负：它是物种数量，不是有符号量';
    if (c > 0 && names.length !== c) {
      return `tracers 声明 count ${c} 但 ${names.length} 个 names：每个物种一个名字，否则槽位没有handle`;
    }
    if (c === 0 && names.length > 0) return 'tracers 声明了 names 但 count 0：名字没人读';
    if (names.some((s) => !/^[A-Za-z_]\w*$/.test(String(s)))) {
      return 'tracers names 必须是裸词（字母/下划线开头）';
    }
    return null;
  },
};

// ---------------------------------------------------------------------------
// Rendering & application.
// ---------------------------------------------------------------------------

function renderValue(field, raw) {
  const s = String(raw).trim();
  if (field.kind === 'num') {
    const n = Number(s);
    if (!Number.isFinite(n)) throw new Error(`${field.key} 必须是有限数值（got ${s}）`);
    return s;
  }
  if (field.kind === 'bool') return boolText(s);
  if (field.kind === 'list' || field.kind === 'words') {
    const items = listOf(raw).map((x) => String(x).trim()).filter(Boolean);
    if (items.length === 0) throw new Error(`${field.key} 需要至少一个条目`);
    if (field.kind === 'list') {
      for (const it of items) {
        if (!Number.isFinite(Number(it))) throw new Error(`${field.key} 的条目 ${it} 不是有限数值`);
      }
    } else {
      for (const it of items) {
        if (!/^[A-Za-z_][\w.\/-]*$/.test(it)) throw new Error(`${field.key} 的条目 ${it} 不是合法词`);
      }
    }
    return `(${items.join(' ')})`;
  }
  // word
  if (field.options && !field.options.includes(s)) {
    throw new Error(`${field.key} 只能取 ${field.options.join('/')}`);
  }
  return s;
}

/** 有效字段列表：动态块（tracerInjection）按上下文生成字段。 */
function fieldsOf(spec, ctx) {
  if (spec.dynamic) return (ctx[spec.dynamic] || []).map((n) => ({ key: n, kind: 'num', group: 'basic' }));
  return spec.fields;
}

/** Validate + render one sub-block's inner statements (throws on a guard). */
export function renderSubBlockLines(blockId, values, ctx = {}) {
  const spec = SUB_BLOCKS[blockId];
  if (!spec) throw new Error(`pipeSubBlocks: unknown block '${blockId}'`);
  const v = { ...(values || {}) };
  if (spec.keys) {
    for (const k of Object.keys(v)) {
      if (v[k] === undefined || String(v[k]).trim() === '') continue;
      if (!spec.keys.includes(k)) {
        throw new Error(`${blockId} declares unknown key '${k}': 该块只有 ${spec.keys.join(', ')} 可读（内核 fatal）`);
      }
    }
  }
  const fields = fieldsOf(spec, ctx);
  if (spec.check) {
    const err = spec.check(v, ctx);
    if (err) throw new Error(err);
  }
  const lines = [];
  for (const f of fields) {
    const raw = v[f.key];
    if (raw === undefined || raw === null || String(raw).trim() === '') {
      if (f.required) throw new Error(`${blockId}.${f.key} 是必需字段`);
      continue;
    }
    lines.push(`${f.key} ${renderValue(f, raw)};`);
  }
  if (lines.length === 0) throw new Error(`${blockId} 块为空：留空请用「清除本块」，内核不接受声明了却读不到东西的块`);
  return lines;
}

/**
 * Upsert (or remove) one nested sub-block inside the named pipe entry.
 * `values` null/undefined removes the block. Every OTHER statement of the
 * entry — geometry, devices, sibling nested blocks, scalar lists, comments —
 * is kept byte-for-byte and in its original order.
 *
 * Removal deliberately touches only the block statement: a sub-block key such
 * as `leak { diameter … }` shares its spelling with the flat pipe key
 * `diameter`, and the flat one is a different declaration the kernel reads
 * through `pd.getScalar("diameter")`. Dropping it here would silently resize
 * the pipe.
 */
export function applyPipeSubBlock(caseText, pipeName, blockId, values, ctx = {}) {
  const spec = SUB_BLOCKS[blockId];
  if (!spec) throw new Error(`pipeSubBlocks: unknown block '${blockId}'`);
  const entry = pipeEntrySpan(caseText, pipeName);
  if (!entry) throw new Error(`pipes{} 中找不到管段 '${pipeName}'`);
  const others = splitEntryStatements(entry.body)
    .filter((s) => s.name !== blockId)
    .map((s) => s.text);
  if (values !== null && values !== undefined) {
    const lines = renderSubBlockLines(blockId, values, ctx);
    others.push(`${blockId} { ${lines.join(' ')} }`);
  }
  const bodyText = others.length ? ` ${others.join(' ')} ` : ' ';
  return caseText.slice(0, entry.start) + bodyText + caseText.slice(entry.end);
}

function blockKeySet(spec, ctx) {
  const set = new Set();
  for (const k of spec.keys || []) set.add(k);
  if (spec.dynamic) for (const n of (ctx[spec.dynamic] || [])) set.add(n);
  return set;
}

/** Read one nested sub-block back as { key: rawValue } (lists as arrays). */
export function parsePipeSubBlock(caseText, pipeName, blockId) {
  const entry = pipeEntrySpan(caseText, pipeName);
  if (!entry) return null;
  for (const s of splitEntryStatements(entry.body)) {
    if (s.kind !== 'block' || s.name !== blockId) continue;
    const inner = s.text.slice(s.text.indexOf('{') + 1);
    const close = inner.lastIndexOf('}');
    const body = close >= 0 ? inner.slice(0, close) : inner;
    const out = {};
    for (const stmt of splitEntryStatements(body)) {
      const code = stmt.text.replace(/\/\/.*$/gm, '').replace(/#.*$/gm, '')
        .replace(/;$/, '').trim();
      const m = /^(\w+)\s+(.*)$/.exec(code);
      if (!m) continue;
      const raw = m[2].trim();
      if (/^\(.*\)$/.test(raw)) out[m[1]] = raw.slice(1, -1).split(/[\s,]+/).filter(Boolean);
      else out[m[1]] = raw;
    }
    return out;
  }
  return null;
}

// ---------------------------------------------------------------------------
// Case-level tracers{}.
// ---------------------------------------------------------------------------

/** 算例级 tracers{} -> {count, names:[..]}；未声明返回 null。 */
export function parseTracers(caseText) {
  const sec = sectionSpan(caseText, 'tracers');
  if (!sec) return null;
  const out = { count: undefined, names: [] };
  for (const stmt of splitEntryStatements(sec.body)) {
    const code = stmt.text.replace(/\/\/.*$/gm, '').replace(/#.*$/gm, '')
      .replace(/;$/, '').trim();
    const m = /^(\w+)\s+(.*)$/.exec(code);
    if (!m) continue;
    if (m[1] === 'count') out.count = Number(m[2]);
    else if (m[1] === 'names') {
      out.names = m[2].trim().replace(/^\(|\)$/g, '').split(/[\s,]+/).filter(Boolean);
    }
  }
  return out;
}

/** 算例 tracers 的物种名（未声明 -> []）。供 tracerInjection 的动态字段用。 */
export function tracerNamesOf(caseText) {
  const t = parseTracers(caseText);
  return t ? t.names : [];
}

/** 写入或移除顶层 tracers{ count N; names (...) }（整块替换）。 */
export function applyTracers(caseText, values) {
  if (values === null || values === undefined) return removeTopBlock(caseText, 'tracers');
  const v = { ...values };
  const err = TRACERS_SPEC.check(v);
  if (err) throw new Error(err);
  const names = listOf(v.names);
  const count = v.count === undefined ? names.length : num(v.count);
  const lines = [`count ${count};`, `names (${names.join(' ')});`];
  return upsertTopBlock(caseText, 'tracers', lines);
}

function upsertTopBlock(caseText, name, lines) {
  const sec = sectionSpan(caseText, name);
  const block = `${name}\n{\n    ${lines.join('\n    ')}\n}`;
  if (!sec) {
    const sep = caseText.endsWith('\n') ? '' : '\n';
    return `${caseText}${sep}${block}\n`;
  }
  return `${caseText.slice(0, sec.opener)}${block}${caseText.slice(sec.end + 1)}`;
}

function removeTopBlock(caseText, name) {
  const sec = sectionSpan(caseText, name);
  if (!sec) return caseText;
  let out = caseText.slice(0, sec.opener) + caseText.slice(sec.end + 1);
  out = out.replace(/\n[ \t]*\n(\s*\})/, '\n$1');
  return out;
}

// ---------------------------------------------------------------------------
// Panel advisories: dependency / mutex / engine-scope notes, kernel-aligned
// and non-blocking — the kernel keeps the fatal guard at solve time. Same
// two-layer contract as dictBlocks' waxThermalWarning / correlationScopeWarning.
// ---------------------------------------------------------------------------

/**
 * 一条管段上六个子块的全部提示。返回 [{ block, level, msg }]，level:
 * 'warn'  = 内核会 fatal，但写回不阻断（求解时仍拒）；
 * 'info'  = 求解器档位差异（稳态读 / 瞬态 fatal）。
 */
/**
 * 稳态温度推进只骑在 blackoil / pvt 网络上（network.cpp:5423 对常物性网络的
 * 任何热键 / insulation 直接 fatal）。界面按 fluid 段里是否出现这两种填充判定。
 */
export function fluidIsMarched(text) {
  return /(^|[^A-Za-z0-9_])(blackoil|pvt)\s*\{/.test(String(text || ""));
}

export function subBlockAdvisories(caseText, pipeName, ctx = {}) {
  const flat = pipeEntryFlatKv(caseText, pipeName) || {};
  const out = [];
  for (const blockId of SUB_BLOCK_NAMES) {
    const spec = SUB_BLOCKS[blockId];
    const values = parsePipeSubBlock(caseText, pipeName, blockId);
    if (values === null) continue;
    if (spec.dependency) {
      const msg = spec.dependency(flat);
      if (msg) out.push({ block: blockId, level: 'warn', msg });
    }
    if (spec.conflict) {
      for (const k of spec.conflict) {
        if (flat[k] !== undefined || parsePipeSubBlock(caseText, pipeName, k) !== null) {
          out.push({ block: blockId, level: 'warn', msg: spec.conflictNote });
          break;
        }
      }
    }
    if (blockId === 'controllers') {
      out.push({ block: blockId, level: 'info', msg: `${SUB_BLOCKS.controllers.note}` });
    }
    if (blockId === 'heatExchanger') {
      out.push({ block: blockId, level: 'info', msg: `${SUB_BLOCKS.heatExchanger.note}` });
    }
    // 常物性网络上的热声明：内核 5423 fatal，界面先说清楚该换哪种流体填充。
    if ((blockId === 'heatExchanger' || blockId === 'insulation')
      && !fluidIsMarched(caseText)) {
      out.push({
        block: blockId,
        level: 'warn',
        msg: '本算例的 fluid 既不是 blackoil 也不是 pvt：稳态温度推进需要可推进的流体填充，'
          + '内核 5423 会对这条管的热键直接 fatal。请先在流体页选 blackoil / pvt 填充。',
      });
    }
    if (blockId === 'tracerInjection') {
      const names = tracerNamesOf(caseText);
      if (names.length === 0) {
        out.push({ block: blockId, level: 'warn', msg: '本算例没有 tracers{}：tracerInjection 注入的物种没有槽位（内核 fatal）。请在算例页声明 tracers{ count N; names (...) }。' });
      } else {
        for (const k of Object.keys(values)) {
          if (!names.includes(k)) {
            out.push({ block: blockId, level: 'warn', msg: `tracerInjection 的 '${k}' 不在 tracers names (${names.join(' ')}) 里（内核 fatal）。` });
          }
        }
      }
    }
    if (blockId === 'survey' && flat.elevation !== undefined) {
      out.push({ block: blockId, level: 'warn', msg: 'survey 与 elevation 同时声明时，内核要求 elevation 与测斜积分一致（容差 1e-9·max(|length|,1)），否则 fatal。' });
    }
  }
  return out;
}
