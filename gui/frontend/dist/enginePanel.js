// 5.702 (GUI engine coverage): pure helpers for the generic all-engines panel.
// 106 built `chflow-*` binaries get a row (bin / category / path); selecting a
// row runs the current case text through `run_engine_text` and shows raw
// stdout/stderr. Kept DOM-free so node --test can lock the filtering logic.

export function engineCategory(path) {
  const s = String(path || '').replace(/\\/g, '/');
  if (s.includes('/3d/apps/')) return '3d';
  if (s.includes('/1d/apps/')) return '1d';
  if (s.includes('/coupling/apps/')) return 'coupling';
  if (s.includes('/pvt/apps/')) return 'pvt';
  if (s.includes('/Resources/bin/')) return 'packaged';
  return 'other';
}

export function normalizeEngineEntries(entries) {
  const seen = new Set();
  const rows = [];
  for (const raw of Array.isArray(entries) ? entries : []) {
    if (!raw) continue;
    const bin = String(raw.bin || '').trim().replace(/\.exe$/i, '');
    if (!bin.startsWith('chflow-')) continue;
    if (seen.has(bin)) continue;
    seen.add(bin);
    rows.push({
      bin,
      path: String(raw.path || ''),
      category: String(raw.category || engineCategory(raw.path || '')),
      exists: raw.exists !== false,
    });
  }
  rows.sort((a, b) => a.bin.localeCompare(b.bin));
  return rows;
}

export function filterEngineEntries(entries, query) {
  const q = String(query || '').trim().toLowerCase();
  const rows = normalizeEngineEntries(entries);
  if (!q) return rows;
  return rows.filter((e) =>
    e.bin.toLowerCase().includes(q) || e.category.toLowerCase().includes(q));
}

export function engineCoverage(entries) {
  const rows = normalizeEngineEntries(entries);
  const byCategory = {};
  for (const e of rows) byCategory[e.category] = (byCategory[e.category] || 0) + 1;
  return { total: rows.length, byCategory };
}

export function formatEngineRun(result) {
  if (!result) return '未返回结果';
  const head = `${result.ok ? '成功' : '失败'} · exit ${result.exit_code} · ${result.elapsed_ms} ms`;
  const out = String(result.stdout || '').trim();
  const err = String(result.stderr || '').trim();
  return [head, out ? `--- stdout ---\n${out}` : '--- stdout ---\n(空)',
    err ? `--- stderr ---\n${err}` : ''].filter(Boolean).join('\n');
}
