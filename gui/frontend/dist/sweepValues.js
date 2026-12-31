/**
 * F19 parameter-sweep value handling (空值及非法值修复).
 *
 * Pure helpers shared by the sweep runner and node --test. The old runner did
 * `split(',').map(Number).filter(Number.isFinite)`: an empty token parsed to
 * Number('') === 0 and was silently swept as a zero, and a bare token like
 * `abc` was silently dropped so the user never learned which values were
 * ignored. `parseSweepValues` keeps empty tokens as separators, reports every
 * non-numeric token in `invalid`, and `validateSweepValues` checks the
 * parameter's physical domain before any engine process is launched.
 */

/** Split a comma/semicolon/whitespace separated value list. */
export function parseSweepValues(text) {
  const tokens = String(text ?? '').split(/[,;\s]+/).filter((s) => s.length > 0);
  const values = [];
  const invalid = [];
  for (const tok of tokens) {
    const v = Number(tok);
    if (Number.isFinite(v)) values.push(v);
    else invalid.push(tok);
  }
  return { values, invalid };
}

/** Parameters whose value must be strictly positive. */
export const POSITIVE_SWEEP_PARAMS = ['pipeDiameter', 'pipeLength', 'dt', 'endTime'];
/** Parameters whose value must be non-negative. */
export const NONNEGATIVE_SWEEP_PARAMS = [
  'valveCloseStart', 'valveCloseEnd', 'valveOpenStart', 'valveOpenEnd',
  'scheduleCloseStart', 'scheduleCloseEnd', 'scheduleOpenStart', 'scheduleOpenEnd',
  'closedK', 'scheduleOpenRate',
];

/**
 * Physical-domain check for one parameter's value list. Returns null when the
 * list is valid, otherwise a human-readable message naming the bad values.
 */
export function validateSweepValues(values, param) {
  const list = values || [];
  if (!list.length) return '取值列表为空：请输入至少一个数值。';
  for (const v of list) {
    if (!Number.isFinite(v)) return `取值 ${v} 不是有限数值。`;
  }
  if (POSITIVE_SWEEP_PARAMS.includes(param)) {
    const bad = list.filter((v) => !(v > 0));
    if (bad.length) return `参数 ${param} 必须为正数，非法取值：${bad.join(', ')}`;
  }
  if (NONNEGATIVE_SWEEP_PARAMS.includes(param)) {
    const bad = list.filter((v) => v < 0);
    if (bad.length) return `参数 ${param} 不能为负，非法取值：${bad.join(', ')}`;
  }
  if (param === 'reportEvery') {
    const bad = list.filter((v) => !(Number.isInteger(v) && v >= 1));
    if (bad.length) return `参数 reportEvery 必须为正整数，非法取值：${bad.join(', ')}`;
  }
  return null;
}
