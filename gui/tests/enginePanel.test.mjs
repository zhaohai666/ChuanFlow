import test from 'node:test';
import assert from 'node:assert/strict';
import {
  engineCategory, normalizeEngineEntries, filterEngineEntries,
  engineCoverage, formatEngineRun,
} from '../frontend/dist/enginePanel.js';

test('engineCategory classifies dev trees and packaged bins', () => {
  assert.equal(engineCategory('build/src/3d/apps/chflow-3d-soot'), '3d');
  assert.equal(engineCategory('build/src/1d/apps/chflow-1d-steady'), '1d');
  assert.equal(engineCategory('build/src/coupling/apps/chflow-coupled-1d3d'), 'coupling');
  assert.equal(engineCategory('build/src/pvt/apps/chflow-pvt-flash'), 'pvt');
  assert.equal(engineCategory('App.app/Contents/Resources/bin/chflow-3d-soot'), 'packaged');
  assert.equal(engineCategory('weird/bin/chflow-x'), 'other');
});

test('normalizeEngineEntries filters non-chflow, .exe suffix and duplicates', () => {
  const rows = normalizeEngineEntries([
    { bin: 'chflow-3d-b', path: '/x/3d/apps/chflow-3d-b', category: '3d' },
    { bin: 'chflow-3d-b.exe', path: '/y/chflow-3d-b.exe' },
    { bin: 'chflow-1d-a', path: '/x/1d/apps/chflow-1d-a' },
    { bin: 'not-an-engine', path: '/x/note' },
    null,
  ]);
  assert.deepEqual(rows.map((r) => r.bin), ['chflow-1d-a', 'chflow-3d-b']);
  assert.equal(rows.length, 2);
});

test('filterEngineEntries searches bin and category', () => {
  const rows = [
    { bin: 'chflow-3d-soot', path: '/x/3d/apps/chflow-3d-soot', category: '3d' },
    { bin: 'chflow-1d-steady', path: '/x/1d/apps/chflow-1d-steady', category: '1d' },
    { bin: 'chflow-coupled-1d3d', path: '/x/coupling/apps/chflow-coupled-1d3d', category: 'coupling' },
  ];
  assert.equal(filterEngineEntries(rows, 'soot').length, 1);
  assert.equal(filterEngineEntries(rows, '1d').length, 2);
  assert.equal(filterEngineEntries(rows, '').length, 3);
});

test('engineCoverage counts all categories', () => {
  const c = engineCoverage([
    { bin: 'chflow-3d-a', path: '/x/3d/apps/a' },
    { bin: 'chflow-3d-b', path: '/x/3d/apps/b' },
    { bin: 'chflow-1d-a', path: '/x/1d/apps/a' },
  ]);
  assert.deepEqual(c, { total: 3, byCategory: { '3d': 2, '1d': 1 } });
});

test('formatEngineRun surfaces ok/exit/stdout/stderr', () => {
  const txt = formatEngineRun({ ok: true, exit_code: 0, elapsed_ms: 12, stdout: 'hello\n', stderr: '' });
  assert.match(txt, /成功 · exit 0 · 12 ms/);
  assert.match(txt, /hello/);
  const bad = formatEngineRun({ ok: false, exit_code: 1, elapsed_ms: 3, stdout: '', stderr: 'boom' });
  assert.match(bad, /失败 · exit 1/);
  assert.match(bad, /boom/);
});
