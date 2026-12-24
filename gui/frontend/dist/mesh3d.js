/**
 * 5.651 (P1-10/P1-15 GUI): pure helpers for the 3D setup forms and the
 * cell-level mesh-quality report. Node --test covers them directly; app.js
 * only binds the DOM inputs and writes the resulting blocks back into the
 * case dictionary textarea.
 */

/** Find a top-level `name { ... }` block: returns [start, end) or null. */
export function findDictBlock(text, name) {
  const re = new RegExp(`(^|[\\n{;])\\s*${name}\\s*\\{`, 'g');
  const m = re.exec(text);
  if (!m) return null;
  const start = text.indexOf('{', m.index);
  let depth = 0;
  for (let i = start; i < text.length; i += 1) {
    if (text[i] === '{') depth += 1;
    else if (text[i] === '}') {
      depth -= 1;
      if (depth === 0) return [m.index + (m[1] ? m[1].length : 0), i + 1];
    }
  }
  return null;
}

/** Insert a block before the end, or replace an existing block of same name. */
export function upsertDictBlock(text, name, body) {
  const block = `${name}\n{\n${body.split('\n').map((l) => `    ${l}`).join('\n')}\n}`;
  const span = findDictBlock(text, name);
  if (span) return text.slice(0, span[0]) + block + text.slice(span[1]);
  return `${text.replace(/\s*$/, '')}\n\n${block}\n`;
}

const vec = (v) => {
  const a = Array.isArray(v) ? v : String(v).replace(/[()]/g, '').trim().split(/[\s,]+/).map(Number);
  return `(${a.map((x) => Number.isFinite(x) ? x : 0).join(' ')})`;
};

/** Boundary-condition block fragment for one patch. */
export function boundaryBlock({ patch = 'left', u = [0, 0, 0], p = 0, alpha = 0 } = {}) {
  return `${patch} { U ${vec(u)}; p ${Number(p)}; alphaType fixedValue; alpha ${Number(alpha)}; }`;
}

/** Insert or replace one `patch { ... }` line inside the top-level patches block. */
export function upsertPatchBlock(text, patch, fragment) {
  const span = findDictBlock(text, 'patches');
  if (!span) return upsertDictBlock(text, 'patches', fragment);
  const body = text.slice(span[0], span[1]);
  const re = new RegExp(`${patch}\\s*\\{[^{}]*\\}`);
  const updated = re.test(body) ? body.replace(re, fragment) : body.replace(/\}\s*$/, `    ${fragment}\n}`);
  return text.slice(0, span[0]) + updated + text.slice(span[1]);
}

/** Turbulence block for the main 3D solver (RANS + field-level RSM/LES). */
export function turbulenceBlock({ model = 'kOmegaSST', intensity = 0.05, testRatio = 2, cdes = 0.5, aplus = 26 } = {}) {
  const lines = [`model ${model};`, `intensity ${Number(intensity)};`];
  if (/dynamic/i.test(model)) lines.push(`testRatio ${Number(testRatio)};`);
  if (/wmles/i.test(model)) {
    lines.push(`Cdes ${Number(cdes)};`, `Aplus ${Number(aplus)};`, 'kappa 0.41;');
  }
  return lines.join('\n');
}

/** Apply turbulence + schemes + solver + optional patch B/C into case text. */
export function applyThreeDSetup(text, v = {}) {
  let out = text;
  if (v.patch) out = upsertPatchBlock(out, v.patch, boundaryBlock(v));
  if (v.model) out = upsertDictBlock(out, 'turbulence', turbulenceBlock(v));
  if (v.div || v.laplacian || v.grad || v.ddt) {
    const lines = [];
    if (v.ddt) lines.push(`ddt ${v.ddt};`);
    if (v.div) lines.push(`div ${v.div};`);
    if (v.laplacian) lines.push(`laplacian ${v.laplacian};`);
    if (v.grad) lines.push(`grad ${v.grad};`);
    out = upsertDictBlock(out, 'schemes', lines.join('\n'));
  }
  const kind = v.solverKind === 'piso' ? 'piso' : 'simple';
  if (v.linearSolver || v.dt || v.endTime || v.maxIterations || v.linearTol) {
    const lines = [];
    if (v.linearSolver) lines.push(`linearSolver ${v.linearSolver};`);
    if (v.maxIterations) lines.push(`maxIterations ${Number(v.maxIterations)};`);
    if (v.linearTol) lines.push(`linearTol ${Number(v.linearTol)};`);
    if (kind === 'piso') {
      if (v.dt) lines.push(`dt ${Number(v.dt)};`);
      if (v.endTime) lines.push(`endTime ${Number(v.endTime)};`);
    } else if (v.endTime) {
      lines.push(`endTime ${Number(v.endTime)};`);
    }
    out = upsertDictBlock(out, kind, lines.join('\n'));
  }
  return out;
}

/** Cell volume from face rings (divergence theorem about the cell centroid). */
function faceCellVolume(points, faces) {
  if (!faces || !faces.length) return null;
  let cx = 0, cy = 0, cz = 0, n = 0;
  const seen = new Set();
  for (const ring of faces) for (const id of ring) if (!seen.has(id)) {
    seen.add(id); cx += points[id].x; cy += points[id].y; cz += points[id].z; n += 1;
  }
  if (!n) return null;
  cx /= n; cy /= n; cz /= n;
  let vol = 0;
  for (const ring of faces) {
    if (ring.length < 3) continue;
    for (let i = 1; i + 1 < ring.length; i += 1) {
      const a = points[ring[0]], b = points[ring[i]], c = points[ring[i + 1]];
      const ax = a.x - cx, ay = a.y - cy, az = a.z - cz;
      const bx = b.x - cx, by = b.y - cy, bz = b.z - cz;
      const dx = c.x - cx, dy = c.y - cy, dz = c.z - cz;
      vol += (ax * (by * dz - bz * dy) + ay * (bz * dx - bx * dz) + az * (bx * dy - by * dx)) / 6;
    }
  }
  return Math.abs(vol);
}

/** Cell volume from a vertex fan (fallback when the VTU has no faces). */
function vertexCellVolume(points, vids) {
  if (!vids || vids.length < 4) return 0;
  const p0 = points[vids[0]];
  let vol = 0;
  for (let i = 1; i + 1 < vids.length; i += 1) {
    const b = points[vids[i]], c = points[vids[i + 1]];
    const bx = b.x - p0.x, by = b.y - p0.y, bz = b.z - p0.z;
    const cx = c.x - p0.x, cy = c.y - p0.y, cz = c.z - p0.z;
    vol += Math.abs(bx * (cy * cz - bz * cy) + by * (bz * cx - bx * cz) + bz * (bx * cy - by * cx)) / 6;
  }
  return vol;
}

/**
 * Mesh-quality metrics over a parsed VTU (workspace.parseVtu):
 * volume min/mean/max, bounding-box aspect ratio (max/min extent), and the
 * count of cells with aspect > 10 or zero volume.
 */
export function meshQuality(vtu) {
  if (!vtu || !vtu.points || !vtu.cells || !vtu.cells.length) return null;
  const { points, cells, cellFaces } = vtu;
  let minV = Infinity, maxV = -Infinity, sumV = 0;
  let minA = Infinity, maxA = 0, sumA = 0;
  let bad = 0, zero = 0;
  const hist = [0, 0, 0, 0, 0]; // aspect <=1..2, 2..5, 5..10, 10..20, >20
  for (let k = 0; k < cells.length; k += 1) {
    const vids = cells[k];
    let xlo = Infinity, ylo = Infinity, zlo = Infinity;
    let xhi = -Infinity, yhi = -Infinity, zhi = -Infinity;
    for (const id of vids) {
      const p = points[id];
      if (!p) continue;
      xlo = Math.min(xlo, p.x); xhi = Math.max(xhi, p.x);
      ylo = Math.min(ylo, p.y); yhi = Math.max(yhi, p.y);
      zlo = Math.min(zlo, p.z); zhi = Math.max(zhi, p.z);
    }
    const ex = xhi - xlo, ey = yhi - ylo, ez = zhi - zlo;
    const ext = [ex, ey, ez].filter((e) => Number.isFinite(e));
    const emax = Math.max(...ext), emin = Math.min(...ext);
    const aspect = emin > 1e-30 ? emax / emin : Infinity;
    let vol = cellFaces && cellFaces[k] ? faceCellVolume(points, cellFaces[k]) : null;
    if (vol === null || !Number.isFinite(vol)) vol = ex * ey * ez;
    if (!Number.isFinite(vol) || vol <= 0) { zero += 1; bad += 1; vol = 0; }
    minV = Math.min(minV, vol); maxV = Math.max(maxV, vol); sumV += vol;
    if (Number.isFinite(aspect)) {
      minA = Math.min(minA, aspect); maxA = Math.max(maxA, aspect); sumA += aspect;
    } else maxA = Infinity;
    if (aspect > 10 || vol === 0) bad += 1;
    if (aspect <= 2) hist[0] += 1;
    else if (aspect <= 5) hist[1] += 1;
    else if (aspect <= 10) hist[2] += 1;
    else if (aspect <= 20) hist[3] += 1;
    else hist[4] += 1;
  }
  const n = cells.length;
  return {
    cells: n, minVolume: minV, maxVolume: maxV, meanVolume: sumV / n,
    minAspect: minA, maxAspect: maxA, meanAspect: sumA / n,
    badCells: bad, zeroVolumeCells: zero, aspectHistogram: hist,
  };
}
