// 5.673 GUI 词表覆盖 / 缺词面板 dataset test (node --test, zero deps).
//
// Independently re-derives the coverage claim from the generated dataset:
//   * total == covered + missingCount, and the counts match the arrays;
//   * every "covered" word really occurs as a whole word in the GUI bundle
//     (dictCoverage.js itself excluded — it is the dataset, not a panel);
//   * every "missing" word really does NOT occur in the GUI bundle;
//   * every missing entry points at an existing kernel source line that
//     contains the caseDict.has/getDict literal (file:line is live).
import test from 'node:test';
import assert from 'node:assert/strict';
import fs from 'node:fs';
import path from 'node:path';
import { fileURLToPath, pathToFileURL } from 'node:url';

const HERE = path.dirname(fileURLToPath(import.meta.url));
const DIST = path.resolve(HERE, '../frontend/dist');
const ROOT = path.resolve(HERE, '../..');
const { DICT_COVERAGE: C } = await import(pathToFileURL(path.join(DIST, 'dictCoverage.js')).href);

const guiBundle = () => {
  const parts = [];
  for (const f of fs.readdirSync(DIST)) {
    if (!f.endsWith('.js') || f === 'dictCoverage.js') continue;
    parts.push(fs.readFileSync(path.join(DIST, f), 'utf8'));
  }
  return parts.join('\n');
};

test('dictCoverage: 计数自洽且数组一致', () => {
  assert.equal(C.total, C.covered + C.missingCount);
  assert.equal(C.coveredWords.length, C.covered);
  assert.equal(C.missing.length, C.missingCount);
  assert.ok(C.total >= 60, `universe too small: ${C.total}`);
  assert.ok(Math.abs(C.missingRatio - C.missingCount / C.total) < 1e-4);
});

test('dictCoverage: 已覆盖词确在 GUI bundle，缺词确不在（排除数据集自身）', () => {
  const blob = guiBundle();
  for (const w of C.coveredWords) {
    assert.match(blob, new RegExp('\\b' + w + '\\b'), `covered word ${w} not in GUI bundle`);
  }
  for (const m of C.missing) {
    assert.ok(!new RegExp('\\b' + m.word + '\\b').test(blob), `missing word ${m.word} actually appears in GUI bundle`);
  }
});

test('dictCoverage: 每个缺词的 file:line 指向含 caseDict 字面量的内核行', () => {
  for (const m of C.missing) {
    const [rel, lineStr] = m.where.split(':');
    const lineNo = Number(lineStr);
    const src = fs.readFileSync(path.join(ROOT, rel), 'utf8').split('\n');
    const line = src[lineNo - 1] || '';
    assert.ok(line.includes(`caseDict.has("${m.word}")`) || line.includes(`caseDict.getDict("${m.word}")`),
      `${m.word}: ${m.where} does not read that block: ${line.trim()}`);
  }
});

test('dictCoverage: 面板/并行入口/批算面板的静态挂点齐全', () => {
  const html = fs.readFileSync(path.join(DIST, 'index.html'), 'utf8');
  const app = fs.readFileSync(path.join(DIST, 'app.js'), 'utf8');
  for (const id of ['dictCoveragePanel', 'dictCoverageSummary', 'dictCoverageFilter', 'dictCoverageList']) {
    assert.ok(html.includes(`id="${id}"`), `index.html missing #${id}`);
  }
  for (const id of ['tbRunMpi', 'menuRunMpi', 'batchAddRowBtn', 'batchRunBtn', 'batchMetric', 'batchTable', 'batchResultTable', 'batchSensChart']) {
    assert.ok(html.includes(`id="${id}"`), `index.html missing #${id}`);
  }
  assert.ok(html.includes('data-tab="batch"') && html.includes('id="tab-batch"'), 'batch tab missing');
  assert.ok(app.includes("invoke('mpi_status')") && app.includes("invoke('start_mpi_case'"), 'app.js must call mpi_status/start_mpi_case');
  assert.ok(app.includes("invoke('run_case_texts'"), 'app.js must use the batch primitive');
  assert.ok(app.includes('DICT_COVERAGE'), 'app.js must consume DICT_COVERAGE');
});