/**
 * Result-table export surface: the steady / transient / coupled solver
 * results become CSV (RFC4180), a JSON document or a Markdown report, all
 * converted through the same display unit system as the panels (units.js).
 *
 * The builders are pure — no DOM and no Tauri imports at module level, so
 * `node --test` covers the escaping, the unit conversion and the report
 * shape. The single browser-side helper (`downloadText`) feature-checks
 * `document` at call time and throws outside a page.
 */

import { UNIT_SYSTEMS, toDisplay, unitLabel, fmtDisplay } from './units.js';

// ---------------------------------------------------------------------------
// CSV (RFC4180)
// ---------------------------------------------------------------------------

/** RFC4180 field escaping: quote when the text carries , " \r or \n. */
export function csvEscape(value) {
  if (value === null || value === undefined) return '';
  const s = String(value);
  return /[",\r\n]/.test(s) ? `"${s.replace(/"/g, '""')}"` : s;
}

/** Plain decimal / exponential text: never locale grouping. */
function csvNumber(v) {
  const n = Number(v);
  if (!Number.isFinite(n)) return '';
  return String(Number(n.toPrecision(10)));
}

/** Header cell: the display unit (from units.js) rides in brackets. */
function headerCell(col, system) {
  const unit = col.family ? unitLabel(col.family, system) : (col.unit || '');
  return unit ? `${col.label} [${unit}]` : col.label;
}

/** One cell -> CSV text: family columns convert, NaN/missing -> empty. */
function cellText(raw, col, system) {
  if (raw === null || raw === undefined || raw === '') return '';
  if (col.family) return csvNumber(toDisplay(raw, col.family, system));
  if (typeof raw === 'number') return csvNumber(raw);
  return csvEscape(raw);
}

/**
 * columns: [{ key, label, family?, unit? }] (family = units.js name,
 * unit = fixed label for quantities units.js does not convert);
 * rows: array of plain objects. Returns one RFC4180 CSV block ending in \n;
 * an empty column list yields ''.
 */
export function tableToCsv(columns, rows, { unitSystem = UNIT_SYSTEMS.SI } = {}) {
  if (!Array.isArray(columns) || columns.length === 0) return '';
  const header = columns.map((c) => csvEscape(headerCell(c, unitSystem))).join(',');
  const lines = (rows || []).map((row) =>
    columns.map((c) => cellText(row[c.key], c, unitSystem)).join(','));
  return [header, ...lines].join('\n') + '\n';
}

// ---------------------------------------------------------------------------
// JSON document
// ---------------------------------------------------------------------------

function jsonCell(raw, col, system) {
  if (raw === null || raw === undefined || raw === '') return null;
  if (col.family) {
    const d = toDisplay(raw, col.family, system);
    return Number.isFinite(d) ? d : null;
  }
  if (typeof raw === 'number') return Number.isFinite(raw) ? raw : null;
  return String(raw);
}

/**
 * One table -> JSON object: metadata (case name, timestamp, unit system,
 * kernel version) plus the column descriptors and the row array. Values are
 * in the display system named by meta.unitSystem; NaN/missing -> null.
 */
export function tableToJson(columns, rows, meta = {}) {
  const system = meta.unitSystem || UNIT_SYSTEMS.SI;
  return {
    kind: 'chuanflow-results-table',
    version: 1,
    meta: {
      caseName: meta.caseName ?? '',
      exportedAt: meta.exportedAt ?? new Date().toISOString(),
      unitSystem: system,
      kernelVersion: meta.kernelVersion ?? null,
    },
    columns: columns.map((c) => ({
      key: c.key,
      label: c.label,
      family: c.family ?? null,
      unit: c.family ? unitLabel(c.family, system) : (c.unit ?? ''),
    })),
    rows: (rows || []).map((row) =>
      Object.fromEntries(columns.map((c) => [c.key, jsonCell(row[c.key], c, system)]))),
  };
}

// ---------------------------------------------------------------------------
// result shapes -> tables
// ---------------------------------------------------------------------------

export const STEADY_NODE_COLUMNS = [
  { key: 'name', label: '节点' },
  { key: 'p', label: '压力 p', family: 'pressure' },
];

export const STEADY_PIPE_COLUMNS = [
  { key: 'name', label: '管段' },
  { key: 'q', label: '流量 Q', family: 'rate' },
  { key: 'v', label: '流速 v', unit: 'm/s' },
  { key: 're', label: '雷诺数 Re' },
  { key: 'dp', label: '压降 dp', family: 'pressure' },
  { key: 'holdup', label: '持液率' },
  { key: 'regime', label: '流型' },
  { key: 'regimeOutlet', label: '出口流型' },
  { key: 'temperature', label: '出口温度 T', family: 'temperature' },
];

/** Transient samples -> one wide table: t / node pressures / pipe rates. */
export function transientTable(transient) {
  const samples = (transient && transient.samples) || [];
  const nodeNames = (transient && transient.nodeNames && transient.nodeNames.length
    ? transient.nodeNames
    : [...new Set(samples.flatMap((s) => Object.keys(s.pressure || {})))]);
  const pipeNames = (transient && transient.pipeNames && transient.pipeNames.length
    ? transient.pipeNames
    : [...new Set(samples.flatMap((s) => Object.keys(s.flow || {})))]);
  const columns = [
    { key: 't', label: '时间 t', unit: 's' },
    ...nodeNames.map((n) => ({ key: `node:${n}`, label: `节点 ${n} 压力`, family: 'pressure' })),
    ...pipeNames.map((n) => ({ key: `pipe:${n}`, label: `管段 ${n} 流量`, family: 'rate' })),
  ];
  const rows = samples.map((s) => {
    const row = { t: s.t };
    for (const n of nodeNames) row[`node:${n}`] = s.pressure?.[n] ?? null;
    for (const n of pipeNames) row[`pipe:${n}`] = s.flow?.[n] ?? null;
    return row;
  });
  return { columns, rows };
}

/**
 * All available result tables -> one CSV text: each table is its own
 * RFC4180 block, blocks separated by a blank line. '' when nothing solved.
 */
export function resultsCsv({ steady, transient, unitSystem = UNIT_SYSTEMS.SI } = {}) {
  const parts = [];
  if (steady && steady.nodes && steady.nodes.length) {
    parts.push(tableToCsv(STEADY_NODE_COLUMNS, steady.nodes, { unitSystem }));
  }
  if (steady && steady.pipes && steady.pipes.length) {
    parts.push(tableToCsv(STEADY_PIPE_COLUMNS, steady.pipes, { unitSystem }));
  }
  if (transient && transient.samples && transient.samples.length) {
    const t = transientTable(transient);
    parts.push(tableToCsv(t.columns, t.rows, { unitSystem }));
  }
  return parts.join('\n');
}

/**
 * All available result tables -> JSON document text (metadata + tables).
 * Returns null when nothing has been solved yet.
 */
export function resultsJson({
  caseName, unitSystem = UNIT_SYSTEMS.SI, kernelVersion = null,
  steady, transient, coupled, exportedAt,
} = {}) {
  const meta = {
    caseName: caseName || '', unitSystem, kernelVersion,
    exportedAt: exportedAt || new Date().toISOString(),
  };
  const tables = {};
  if (steady && steady.nodes && steady.nodes.length) {
    tables.steadyNodes = tableToJson(STEADY_NODE_COLUMNS, steady.nodes, meta);
  }
  if (steady && steady.pipes && steady.pipes.length) {
    tables.steadyPipes = tableToJson(STEADY_PIPE_COLUMNS, steady.pipes, meta);
  }
  if (transient && transient.samples && transient.samples.length) {
    const t = transientTable(transient);
    tables.transient = tableToJson(t.columns, t.rows, meta);
  }
  if (coupled && coupled.pipes && coupled.pipes.length) {
    tables.coupledPipes = tableToJson(STEADY_PIPE_COLUMNS, coupled.pipes, meta);
  }
  if (!Object.keys(tables).length) return null;
  return JSON.stringify({
    kind: 'chuanflow-results',
    version: 1,
    meta: { ...tables.steadyNodes?.meta || tables.steadyPipes?.meta
      || tables.transient?.meta || tables.coupledPipes?.meta },
    steady: steady ? {
      iterations: steady.iterations ?? null,
      residual: steady.residual ?? null,
      converged: !!steady.converged,
    } : null,
    tables,
  }, null, 2) + '\n';
}

// ---------------------------------------------------------------------------
// Markdown report
// ---------------------------------------------------------------------------

/** One table -> GitHub-flavoured Markdown rows (units in the header). */
function mdTable(columns, rows, system) {
  const head = `| ${columns.map((c) => headerCell(c, system)).join(' | ')} |`;
  const rule = `|${columns.map(() => '---').join('|')}|`;
  const body = rows.map((row) => `| ${columns.map((c) => {
    const raw = row[c.key];
    if (raw === null || raw === undefined || raw === '') return '—';
    if (c.family) return fmtDisplay(raw, c.family, system);
    if (typeof raw === 'number') return Number.isFinite(raw) ? String(raw) : '—';
    return String(raw);
  }).join(' | ')} |`).join('\n');
  return body ? `${head}\n${rule}\n${body}` : `${head}\n${rule}\n| — |`;
}

/** Extremes over the steady result + the whole transient series. */
export function extremeRows({ steady, transient, unitSystem = UNIT_SYSTEMS.SI } = {}) {
  const rows = [];
  const finiteNodes = (steady?.nodes || []).filter((n) => Number.isFinite(n.p));
  if (finiteNodes.length) {
    const hi = finiteNodes.reduce((a, b) => (b.p > a.p ? b : a));
    const lo = finiteNodes.reduce((a, b) => (b.p < a.p ? b : a));
    rows.push({ metric: '稳态最高节点压力', where: `节点 ${hi.name}`, value: fmtDisplay(hi.p, 'pressure', unitSystem) });
    rows.push({ metric: '稳态最低节点压力', where: `节点 ${lo.name}`, value: fmtDisplay(lo.p, 'pressure', unitSystem) });
  }
  const finitePipes = (steady?.pipes || []).filter((p) => Number.isFinite(p.dp));
  if (finitePipes.length) {
    const dp = finitePipes.reduce((a, b) => (Math.abs(b.dp) > Math.abs(a.dp) ? b : a));
    rows.push({ metric: '稳态最大管段压降', where: `管段 ${dp.name}`, value: fmtDisplay(dp.dp, 'pressure', unitSystem) });
  }
  const finiteQ = (steady?.pipes || []).filter((p) => Number.isFinite(p.q));
  if (finiteQ.length) {
    const q = finiteQ.reduce((a, b) => (Math.abs(b.q) > Math.abs(a.q) ? b : a));
    rows.push({ metric: '稳态最大管段流量', where: `管段 ${q.name}`, value: fmtDisplay(q.q, 'rate', unitSystem) });
  }
  const samples = transient?.samples || [];
  let pHi = null;
  let pLo = null;
  let qHi = null;
  for (const s of samples) {
    for (const [n, v] of Object.entries(s.pressure || {})) {
      if (!Number.isFinite(v)) continue;
      if (!pHi || v > pHi.value) pHi = { name: n, t: s.t, value: v };
      if (!pLo || v < pLo.value) pLo = { name: n, t: s.t, value: v };
    }
    for (const [n, v] of Object.entries(s.flow || {})) {
      if (!Number.isFinite(v)) continue;
      if (!qHi || Math.abs(v) > Math.abs(qHi.value)) qHi = { name: n, t: s.t, value: v };
    }
  }
  if (pHi) rows.push({ metric: '瞬态压力峰值', where: `节点 ${pHi.name} @ t=${pHi.t}`, value: fmtDisplay(pHi.value, 'pressure', unitSystem) });
  if (pLo) rows.push({ metric: '瞬态压力谷值', where: `节点 ${pLo.name} @ t=${pLo.t}`, value: fmtDisplay(pLo.value, 'pressure', unitSystem) });
  if (qHi) rows.push({ metric: '瞬态流量峰值', where: `管段 ${qHi.name} @ t=${qHi.t}`, value: fmtDisplay(qHi.value, 'rate', unitSystem) });
  return rows;
}

const EXTREME_COLUMNS = [
  { key: 'metric', label: '指标' },
  { key: 'where', label: '位置' },
  { key: 'value', label: '值' },
];

/**
 * Markdown result report: metadata, network topology summary, the steady
 * node / pipe tables, the transient extremes and the coupled ledger when
 * present. Unsolved parts are stated honestly instead of faked with zeros.
 */
export function buildReport({
  caseName, unitSystem = UNIT_SYSTEMS.SI, kernelVersion = null,
  model, steady, transient, coupled, exportedAt,
} = {}) {
  const u = unitSystem;
  const out = [];
  out.push('# ChuanFlow 结果报告');
  out.push('');
  out.push(`- 算例：${caseName || '未命名'}`);
  out.push(`- 导出时间：${exportedAt || new Date().toISOString()}`);
  out.push(`- 单位制：${u === UNIT_SYSTEMS.OILFIELD ? '油田英制' : '国际单位 SI'}`);
  out.push(`- 内核版本：${kernelVersion || '未知'}`);
  if (steady) {
    out.push(`- 稳态求解：iterations=${steady.iterations} residual=${steady.residual} `
      + `${steady.converged ? '收敛' : '未收敛'}`);
  }
  out.push('');

  out.push('## 网络拓扑');
  out.push('');
  if (model && Array.isArray(model.nodes)) {
    out.push(`节点 ${model.nodes.length} · 管段 ${model.pipes.length} · 源/汇 ${model.sources.length}`);
    out.push('');
    for (const p of model.pipes) out.push(`- ${p.name}：${p.from} → ${p.to}`);
    for (const s of model.sources) out.push(`- 源 ${s.name} @ ${s.node}`);
  } else {
    out.push('（无模型信息）');
  }
  out.push('');

  out.push('## 稳态节点结果');
  out.push('');
  if (steady && steady.nodes.length) out.push(mdTable(STEADY_NODE_COLUMNS, steady.nodes, u));
  else out.push('未求解。');
  out.push('');

  out.push('## 稳态管段结果');
  out.push('');
  if (steady && steady.pipes.length) out.push(mdTable(STEADY_PIPE_COLUMNS, steady.pipes, u));
  else out.push('未求解。');
  out.push('');

  out.push('## 瞬态时序');
  out.push('');
  if (transient && transient.samples.length) {
    out.push(`共 ${transient.samples.length} 帧（dt=${transient.dt}，endTime=${transient.endTime}，`
      + `steps=${transient.steps}）。`);
  } else {
    out.push('未求解。');
  }
  out.push('');

  out.push('## 极值');
  out.push('');
  const extremes = extremeRows({ steady, transient, unitSystem: u });
  if (extremes.length) out.push(mdTable(EXTREME_COLUMNS, extremes, u));
  else out.push('（尚无结果数据）');
  out.push('');

  if (coupled && ((coupled.edges && coupled.edges.length) || coupled.solved)) {
    out.push('## 耦合结果');
    out.push('');
    const edges = coupled.edges && coupled.edges.length ? coupled.edges : [coupled.solved];
    for (const ex of edges) {
      out.push(`- 耦合边 ${ex.edge}：q ${fmtDisplay(ex.q, 'rate', u)} · dp ${fmtDisplay(ex.dp, 'pressure', u)}`
        + ` · 残差 ${Number.isFinite(ex.residual) ? ex.residual.toExponential(3) : '—'}`);
    }
    out.push('');
  }

  return out.join('\n') + '\n';
}

// ---------------------------------------------------------------------------
// browser download fallback (Tauri uses the write_text_file command instead)
// ---------------------------------------------------------------------------

/** Blob + a[download] save. Throws outside a browser page. */
export function downloadText(filename, text, mime = 'text/plain') {
  const doc = globalThis.document;
  if (!doc || typeof doc.createElement !== 'function') {
    throw new Error('当前环境不支持浏览器下载');
  }
  const blob = new Blob([text], { type: `${mime};charset=utf-8` });
  const url = URL.createObjectURL(blob);
  const a = doc.createElement('a');
  a.href = url;
  a.download = filename;
  doc.body.appendChild(a);
  a.click();
  a.remove();
  setTimeout(() => URL.revokeObjectURL(url), 1000);
}
