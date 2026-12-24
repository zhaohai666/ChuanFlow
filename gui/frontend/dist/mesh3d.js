/**
 * 5.651 (P1-10/P1-15 GUI): pure helpers for the 3D setup forms and the
 * cell-level mesh-quality report. Node --test covers them directly; app.js
 * only binds the DOM inputs and writes the resulting blocks back into the
 * case dictionary textarea.
 */

/** Find a top-level `name { ... }` block: returns [start, end) or null. */
export function findDictBlock(text, name) {
  const re = new RegExp(String.raw`(^|[;\n])[ \t]*${name}\s*\{`, 'g');
  const m = re.exec(text);
  if (!m) return null;
  const start = text.indexOf('{', m.index);
  // Preserve delimiter + indentation before the block name, otherwise a block
  // right after `nu 0.01;\n` would get glued to the semicolon on replacement.
  let blockStart = m.index + m[1].length;
  while (text[blockStart] === ' ' || text[blockStart] === '\t') blockStart += 1;
  let depth = 0;
  for (let i = start; i < text.length; i += 1) {
    if (text[i] === '{') depth += 1;
    else if (text[i] === '}') {
      depth -= 1;
      if (depth === 0) return [blockStart, i + 1];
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

// ---------------------------------------------------------------------------
// 5.658: 3D geometry / block mesh generation, prism-layer Gmsh export,
// parallel region partition (decompose) and field time-series / A-B compare
// helpers. Pure functions so node --test covers them without a browser.
// ---------------------------------------------------------------------------

const numStr = (v) => {
  if (!Number.isFinite(Number(v))) return '0';
  return String(Number(v));
};

function parseVec3(v, fallback) {
  const a = Array.isArray(v) ? v.map(Number)
    : String(v ?? '').replace(/[()]/g, '').trim().split(/[\s,]+/).filter(Boolean).map(Number);
  if (a.length !== 3 || a.some((x) => !Number.isFinite(x))) return [...fallback];
  return a;
}

function parseInt3(v, fallback) {
  const a = parseVec3(v, fallback);
  return a.map((x) => Math.max(1, Math.round(x)));
}

/**
 * Build a runnable 3D SIMPLE block-mesh case from a geometry box + cell counts.
 * Emits the same `block { min; max; cells; <face>{name;type;} }` form the
 * kernel's MeshLoader reads, plus a minimal channel setup (inlet U, outlet p,
 * walls, steady upwind schemes).
 */
export function blockMeshCase(v = {}) {
  const lo = parseVec3(v.min, [0, 0, 0]);
  const hi = parseVec3(v.max, [4, 0.2, 0.1]);
  const cells = parseInt3(v.cells, [20, 4, 1]);
  const inletU = parseVec3(v.inletU, [0.1, 0, 0]);
  const nu = Number.isFinite(Number(v.nu)) ? Number(v.nu) : 0.01;
  const output = String(v.output || 'out_3d_generated.vtu').replace(/"/g, '');
  const vec = (a) => `(${a.map(numStr).join(' ')})`;
  return `// 3D block mesh generated by the GUI geometry form (5.658)
block
{
    min   ${vec(lo)};
    max   ${vec(hi)};
    cells ${vec(cells)};

    xmin { name inlet;  type inlet;  }
    xmax { name outlet; type outlet; }
    ymin { name bottom; type wall;   }
    ymax { name top;    type wall;   }
    zmin { name front;  type wall;   }
    zmax { name back;   type wall;   }
}

nu ${numStr(nu)};

patches
{
    inlet  { U ${vec(inletU)}; UType fixedValue;  pType zeroGradient; }
    outlet { UType zeroGradient; p 0;             pType fixedValue;   }
    bottom { U (0 0 0); UType fixedValue; pType zeroGradient; }
    top    { U (0 0 0); UType fixedValue; pType zeroGradient; }
    front  { U (0 0 0); UType fixedValue; pType zeroGradient; }
    back   { U (0 0 0); UType fixedValue; pType zeroGradient; }
}

schemes
{
    ddt       steady;
    div       upwind;
    laplacian corrected;
    grad      corrected;
}

simple
{
    maxIterations 300;
    linearSolver diagonal;
    continuityTol 1e-6;
    pcorrTol 1e-4;
    momentumTol 1e-4;
    relaxU 0.7;
    relaxP 0.2;
    pRelaxStart 0.1;
}

output
{
    vtk "${output}";
}
`;
}

/**
 * Triangular-base prism inflation mesh in Gmsh 2.2 ASCII, mirroring
 * src/3d/src/mesh/prismLayerMesh.cpp. Each rectangular cell of the base is
 * split into two triangles, extruded through nLayers with geometric growth.
 * Returns { text, nodes, prisms, thickness }.
 */
export function prismLayerGmsh(v = {}) {
  const lo = parseVec3(v.min, [0, 0, 0]);
  const hi = parseVec3(v.max, [1, 0.5, 0.1]);
  const nx = Math.max(1, Math.round(Number(v.nx ?? 4)));
  const ny = Math.max(1, Math.round(Number(v.ny ?? 2)));
  const nLayers = Math.max(1, Math.round(Number(v.nLayers ?? 3)));
  const firstHeight = Number(v.firstHeight ?? 0.01);
  const growthRatio = Number(v.growthRatio ?? 1.2);
  if (!(nx >= 1 && ny >= 1 && nLayers >= 1)) throw new Error('prism: nx, ny and nLayers must be positive integers');
  if (!(firstHeight > 0) || !(growthRatio >= 1)) throw new Error('prism: firstHeight must be positive and growthRatio >= 1');
  if (!(hi[0] > lo[0] && hi[1] > lo[1] && hi[2] > lo[2])) throw new Error('prism: base/hi bounds must be strictly above lo');
  const zs = [lo[2]];
  let h = firstHeight, total = 0;
  for (let k = 0; k < nLayers; k += 1) {
    total += h;
    zs.push(zs[k] + h);
    h *= growthRatio;
  }
  if (total > hi[2] - lo[2]) {
    const scale = (hi[2] - lo[2]) / total;
    for (let k = 1; k < zs.length; k += 1) zs[k] = lo[2] + (zs[k] - lo[2]) * scale;
    total = hi[2] - lo[2];
  }
  const nx1 = nx + 1, ny1 = ny + 1;
  const nid = (i, j, k) => 1 + i + nx1 * (j + ny1 * k);
  const lines = ['$MeshFormat', '2.2 0 8', '$EndMeshFormat', '$Nodes'];
  const nNodes = nx1 * ny1 * (nLayers + 1);
  lines.push(String(nNodes));
  for (let k = 0; k <= nLayers; k += 1) {
    for (let j = 0; j < ny1; j += 1) {
      for (let i = 0; i < nx1; i += 1) {
        const x = lo[0] + ((hi[0] - lo[0]) * i) / nx;
        const y = lo[1] + ((hi[1] - lo[1]) * j) / ny;
        lines.push(`${nid(i, j, k)} ${numStr(x)} ${numStr(y)} ${numStr(zs[k])}`);
      }
    }
  }
  lines.push('$EndNodes', '$Elements');
  const nElem = 2 * nx * ny * nLayers;
  lines.push(String(nElem));
  let eid = 1;
  for (let k = 0; k < nLayers; k += 1) {
    for (let j = 0; j < ny; j += 1) {
      for (let i = 0; i < nx; i += 1) {
        const n00 = nid(i, j, k), n10 = nid(i + 1, j, k);
        const n01 = nid(i, j + 1, k), n11 = nid(i + 1, j + 1, k);
        const t00 = nid(i, j, k + 1), t10 = nid(i + 1, j, k + 1);
        const t01 = nid(i, j + 1, k + 1), t11 = nid(i + 1, j + 1, k + 1);
        lines.push(`${eid++} 6 2 0 0 ${n00} ${n10} ${n11} ${t00} ${t10} ${t11}`);
        lines.push(`${eid++} 6 2 0 0 ${n00} ${n11} ${n01} ${t00} ${t11} ${t01}`);
      }
    }
  }
  lines.push('$EndElements');
  return { text: `${lines.join('\n')}\n`, nodes: nNodes, prisms: nElem, thickness: total, zLevels: zs };
}

/** Write/upsert the parallel domain-decomposition region block. */
export function applyDecompose(text, domains = [2, 1, 1]) {
  const d = parseInt3(domains, [1, 1, 1]);
  return upsertDictBlock(text, 'decompose', `domains (${d.join(' ')});`);
}

/** Per-rank structured cell counts for a block + domain decomposition. */
export function partitionPreview(cells = [20, 4, 1], domains = [2, 1, 1]) {
  const c = parseInt3(cells, [1, 1, 1]);
  const d = parseInt3(domains, [1, 1, 1]);
  const split = (n, p) => Array.from({ length: p }, (_, i) =>
    Math.floor(((i + 1) * n) / p) - Math.floor((i * n) / p));
  const cx = split(c[0], d[0]), cy = split(c[1], d[1]), cz = split(c[2], d[2]);
  const ranks = [];
  for (let k = 0; k < d[2]; k += 1) {
    for (let j = 0; j < d[1]; j += 1) {
      for (let i = 0; i < d[0]; i += 1) {
        ranks.push({ ix: i, iy: j, iz: k, cells: cx[i] * cy[j] * cz[k] });
      }
    }
  }
  return { cells: c, domains: d, ranks, total: ranks.reduce((s, r) => s + r.cells, 0) };
}

/** Split a newline/comma separated path list and sort vtu names naturally. */
export function splitSeriesPaths(input) {
  const raw = String(input || '').split(/[\n,;]+/).map((s) => s.trim()).filter(Boolean);
  const seen = new Set();
  return raw.filter((p) => { if (seen.has(p)) return false; seen.add(p); return true; });
}

export function naturalVtuSort(paths) {
  return [...paths].sort((a, b) => a.localeCompare(b, undefined, { numeric: true, sensitivity: 'base' }));
}

// Scalar array for a VTU under the field-view mode selector.
function vtuModeValues(vtu, mode) {
  if (!vtu || !vtu.cells) return null;
  if (mode === 'p') return vtu.cellP || [];
  if (mode === 'u') return (vtu.cellU || []).map((u) => Math.hypot(u[0], u[1], u[2]));
  if (String(mode).startsWith('field:')) {
    const name = String(mode).slice(6);
    const arr = vtu.scalars && vtu.scalars[name];
    return arr || null;
  }
  return null; // vort / q depend on face rings and stay view-only
}

/** Statistics + cellwise difference of two equal-length scalar arrays. */
export function compareScalarArrays(label, a, b) {
  if (!Array.isArray(a) || !Array.isArray(b) || !a.length || a.length !== b.length) {
    return { ok: false, reason: `数组长度不匹配或为空 (${a ? a.length : 0} vs ${b ? b.length : 0})` };
  }
  const n = a.length;
  let maxAbs = 0, sumSq = 0, sumA = 0, sumB = 0, sumD = 0, minA = Infinity, maxA = -Infinity;
  let minB = Infinity, maxB = -Infinity;
  const diff = new Array(n);
  for (let i = 0; i < n; i += 1) {
    const x = Number(a[i]), y = Number(b[i]);
    if (!Number.isFinite(x) || !Number.isFinite(y)) {
      return { ok: false, reason: `非有限值 @ cell ${i}` };
    }
    const d = x - y;
    diff[i] = d;
    const ad = Math.abs(d);
    if (ad > maxAbs) maxAbs = ad;
    sumSq += d * d;
    sumD += d;
    sumA += x; sumB += y;
    minA = Math.min(minA, x); maxA = Math.max(maxA, x);
    minB = Math.min(minB, y); maxB = Math.max(maxB, y);
  }
  return {
    ok: true, label, n, diff,
    maxAbs, rms: Math.sqrt(sumSq / n), l2: Math.sqrt(sumSq),
    meanA: sumA / n, meanB: sumB / n, meanDiff: sumD / n,
    minA, maxA, minB, maxB,
  };
}

/** Topology check + scalar comparison between two parsed VTU fields. */
export function compareVtuScalars(vtuA, vtuB, mode = 'p') {
  if (!vtuA || !vtuB) return { ok: false, reason: '缺少 A 或 B 的 VTU 数据' };
  if (vtuA.cells.length !== vtuB.cells.length) {
    return { ok: false, reason: `单元数不一致 (${vtuA.cells.length} vs ${vtuB.cells.length})` };
  }
  if (vtuA.points.length !== vtuB.points.length) {
    return { ok: false, reason: `顶点数不一致 (${vtuA.points.length} vs ${vtuB.points.length})` };
  }
  let maxCoord = 0;
  for (let i = 0; i < vtuA.points.length; i += 1) {
    const p = vtuA.points[i], q = vtuB.points[i];
    maxCoord = Math.max(maxCoord, Math.abs(p.x - q.x), Math.abs(p.y - q.y), Math.abs(p.z - q.z));
  }
  if (maxCoord > 1e-9) return { ok: false, reason: `网格坐标不一致 (max Δ=${maxCoord.toExponential(2)})` };
  for (let k = 0; k < vtuA.cells.length; k += 1) {
    const ca = vtuA.cells[k], cb = vtuB.cells[k];
    if (ca.length !== cb.length || ca.some((id, i) => id !== cb[i])) {
      return { ok: false, reason: `单元连接关系不一致 @ cell ${k}` };
    }
  }
  const a = vtuModeValues(vtuA, mode);
  const b = vtuModeValues(vtuB, mode);
  if (!a || !b) return { ok: false, reason: '该渲染场不支持 A/B 对比（请选择 p、|U| 或标量场）' };
  return compareScalarArrays(mode, a, b);
}
