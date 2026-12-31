/**
 * Workspace-level pure helpers: the project tree model, the 1D<->3D coupled
 * solver output parser and the ASCII .vtu field reader/renderer. No DOM and
 * no Tauri imports, so node --test covers every branch.
 */

import { fmtDisplay } from './units.js';
import { PIPE_DEST } from './modelSchema.js';
import { ALL_DEVICE_FIELDS, TRACER_FIELDS, CONTROLLER_WORD_TYPES,
  CONTROLLER_STRING_FIELDS, PUMP_MAP_LIST_FIELDS, PUMP_MAP_LIST_KERNEL_KEYS,
  normalizeNumList, WORD_TO_CHOKE_PHASE, WORD_TO_API_CHOKE_THEORY,
  WORD_TO_TWO_PHASE_CHOKE_THEORY } from './editor.js';

// ---------------------------------------------------------------------------
// Project tree
// ---------------------------------------------------------------------------

/**
 * Build the hierarchical project tree shown in the left dock. Every leaf
 * carries a selection target { kind, ref } the property panel understands.
 * `extras` may carry { hasSteady, hasTransient, hasCoupled, coupledEdge }.
 */
export function buildProjectTree(model, extras = {}) {
  const tree = [];

  const fluid = model.fluid || { rho: 850, mu: 0.1 };
  tree.push({
    id: 'fluid',
    label: `流体物性  (ρ ${fluid.rho} · μ ${fluid.mu})`,
    kind: 'group',
    children: [
      { id: 'fluid.rho', label: `密度 ρ = ${fluid.rho} kg/m³`, kind: 'fluid', ref: 'rho' },
      { id: 'fluid.mu', label: `黏度 μ = ${fluid.mu} Pa·s`, kind: 'fluid', ref: 'mu' },
    ],
  });

  const nodeLeaves = model.nodes.map((n) => ({
    id: `node:${n.id}`,
    label:
      n.name +
      (n.pressure !== null && n.pressure !== undefined
        ? `  · 定压`
        : '  · 自由'),
    kind: 'node',
    ref: n.id,
  }));
  const pipeLeaves = model.pipes.map((p) => ({
    id: `pipe:${p.id}`,
    label: `${p.name}  ${p.from} → ${p.to}`,
    kind: 'pipe',
    ref: p.id,
  }));
  const sourceLeaves = model.sources.map((s) => ({
    id: `source:${s.name}`,
    label: `${s.name}  @ ${s.node}  ${s.rate >= 0 ? '+' : ''}${s.rate} m³/s`,
    kind: 'source',
    ref: s.name,
  }));
  const t = model.time || {};
  tree.push({
    id: 'net1d',
    label: `1D 生产管网  (${model.nodes.length} 节点 / ${model.pipes.length} 管段)`,
    kind: 'group',
    children: [
      { id: 'group.nodes', label: `井口/节点 (${model.nodes.length})`, kind: 'group', children: nodeLeaves },
      { id: 'group.pipes', label: `集输管线 (${model.pipes.length})`, kind: 'group', children: pipeLeaves },
      { id: 'group.sources', label: `源/汇 (${model.sources.length})`, kind: 'group', children: sourceLeaves },
      {
        id: 'time',
        label: `瞬态控制  dt ${t.dt} / endTime ${t.endTime}`,
        kind: 'time',
      },
    ],
  });

  if (extras.coupledEdge) {
    tree.push({
      id: 'coupled',
      label: `耦合接口 (1D ↔ 3D)`,
      kind: 'group',
      children: [
        {
          id: 'coupled.edge',
          label: `耦合边 ${extras.coupledEdge}：1D 管段 → 3D 详细的域`,
          kind: 'coupled',
        },
      ],
    });
  }

  const monitorLeaves = [];
  for (const n of model.nodes) {
    monitorLeaves.push({
      id: `mon.node:${n.id}`,
      label: `${n.name} · 压力 p`,
      kind: 'monitor-node',
      ref: n.id,
    });
  }
  for (const p of model.pipes) {
    monitorLeaves.push({
      id: `mon.pipe:${p.id}`,
      label: `${p.name} · 流量 Q`,
      kind: 'monitor-pipe',
      ref: p.id,
    });
  }
  tree.push({
    id: 'monitor',
    label: `监测变量  (${monitorLeaves.length})`,
    kind: 'group',
    children: monitorLeaves,
  });

  if (extras.scenarios && extras.scenarios.length) {
    tree.push({
      id: 'group.scenarios',
      label: `工况 (${extras.scenarios.length})`,
      kind: 'group',
      children: extras.scenarios.map((s) => ({
        id: `scen:${s.id}`,
        label: `${s.name} · ${s.engine === 'transient' ? '瞬态' : '稳态'} · ${s.nOverrides} 项`,
        kind: 'scenario',
        ref: s.id,
      })),
    });
  }

  const resultLeaves = [];
  resultLeaves.push({
    id: 'res.steady',
    label: extras.hasSteady ? '稳态结果 ✓' : '稳态结果（未求解）',
    kind: 'result-steady',
    ok: !!extras.hasSteady,
  });
  resultLeaves.push({
    id: 'res.transient',
    label: extras.hasTransient ? '瞬态时序结果 ✓' : '瞬态时序结果（未求解）',
    kind: 'result-transient',
    ok: !!extras.hasTransient,
  });
  resultLeaves.push({
    id: 'res.coupled',
    label: extras.hasCoupled ? '耦合结果 ✓' : '耦合结果（未求解）',
    kind: 'result-coupled',
    ok: !!extras.hasCoupled,
  });
  tree.push({ id: 'results', label: '仿真结果', kind: 'group', children: resultLeaves });

  return tree;
}

// ---------------------------------------------------------------------------
// 1D<->3D coupled solver output
// ---------------------------------------------------------------------------

function after(text, key) {
  const pos = text.indexOf(key);
  if (pos < 0) return null;
  return text.slice(pos + key.length).trim();
}

/**
 * Parse chflow-coupled-1d3d stdout: "node final p", "pipe final ... Q ... dp",
 * the per-edge solved lines ("coupled solved: edge ... q ... dp ... R ...
 * iterations ... residual ...", or the multi-app "settled <start> edge ..."
 * lines), and the per-seed outer-loop lines. The solved state is collected per
 * edge into `edges` (one record per coupled edge); `solved` stays set to the
 * first edge for the legacy single-edge view. Tolerates the [chflow] prefix;
 * unknown lines are ignored.
 */
export function parseCoupledOutput(out) {
  const clean = out
    .split('\n')
    .map((l) => l.replace('[chflow] ', ''))
    .join('\n');
  const result = {
    nodes: [], // { name, p }
    pipes: [], // { name, q, v, re, dp }
    solved: null, // { edge, q, dp, r, iterations, residual } (first edge, legacy)
    edges: [], // one { edge, q, dp, r, iterations, residual, sweeps } per edge
    seeds: [], // { seed, iterations, converged, dp, q }
    interfaces: [], // { seed, iteration, q, dp, resistance }
    steps: [], // transient single-edge time series { step, t, q, dpNetwork, dpBlock, r, residual, sweeps }
  };
  const edgeByName = new Map();

  const upsertEdge = (rec) => {
    const existing = edgeByName.get(rec.edge);
    if (existing) Object.assign(existing, rec);
    else {
      edgeByName.set(rec.edge, rec);
      result.edges.push(rec);
    }
    if (!result.solved) result.solved = rec;
  };

  for (const raw of clean.split('\n')) {
    const line = raw.trim();
    let m = /^node final p (\S+)$/.exec(line);
    if (m) {
      result.nodes.push({ name: `#${result.nodes.length + 1}`, p: Number(m[1]) });
      continue;
    }
    m = /^node final p (\S+) (\S+)$/.exec(line);
    if (m) {
      // variant with explicit node name
      result.nodes[result.nodes.length - 1] = { name: m[1], p: Number(m[2]) };
      continue;
    }
    m = /^pipe final (\S+) Q (\S+) v (\S+) Re (\S+) dp (\S+)$/.exec(line);
    if (m) {
      result.pipes.push({
        name: m[1], q: Number(m[2]), v: Number(m[3]), re: Number(m[4]), dp: Number(m[5]),
      });
      continue;
    }
    m = /^coupled solved: edge (\S+) q (\S+) dp (\S+) R (\S+) iterations (\d+) residual (\S+)$/.exec(line);
    if (m) {
      upsertEdge({
        edge: m[1], q: Number(m[2]), dp: Number(m[3]), r: Number(m[4]),
        iterations: Number(m[5]), residual: Number(m[6]), sweeps: null,
      });
      continue;
    }
    // multi-app steady/transient ledger: `settled <start> edge <name> q ...
    // dp ... R ... residual ... sweeps ...`; last pass for an edge wins.
    m = /^settled \S+ edge (\S+) q (\S+) dp (\S+) R (\S+) residual (\S+) sweeps (\d+)$/.exec(line);
    if (m) {
      upsertEdge({
        edge: m[1], q: Number(m[2]), dp: Number(m[3]), r: Number(m[4]),
        iterations: null, residual: Number(m[5]), sweeps: Number(m[6]),
      });
      continue;
    }
    m = /^coupled seed (\S+): iterations (\d+)(.*)$/.exec(line);
    if (m) {
      result.seeds.push({
        seed: Number(m[1]),
        iterations: Number(m[2]),
        converged: m[3].includes('converged') && !m[3].includes('not converged'),
      });
      continue;
    }
    // Transient single-edge coupled engine (chflow-coupled-1d3d-transient):
    // per-time-layer ledger `transient step N: t .. q .. dpNetwork .. dpBlock ..
    // R .. residual .. sweeps ..`, the final summary `transient coupled seed N:
    // edge X steps .. q .. dp .. R .. residual .. t ..`, and the per-layer node
    // pressures / pipe rates. Without these the transient coupled run reported
    // "解析失败" because none of the steady `coupled solved` / `pipe final` lines
    // are printed (§5.181 transient coupling).
    m = /^transient step (\d+): (.*)$/.exec(line);
    if (m) {
      const rest = m[2];
      const grab = (key) => {
        const a = after(rest, `${key} `);
        return a ? Number(a.split(/\s+/)[0]) : NaN;
      };
      const q = grab('q');
      // The multi-edge app also prints a `transient step N: t .. passes ..`
      // summary with no per-edge q; only the single-edge ledger carries q, so
      // skip the q-less summary rather than pushing a NaN sample.
      if (Number.isFinite(q)) {
        result.steps.push({
          step: Number(m[1]), t: grab('t'), q,
          dpNetwork: grab('dpNetwork'), dpBlock: grab('dpBlock'),
          r: grab('R'), residual: grab('residual'), sweeps: grab('sweeps'),
        });
      }
      continue;
    }
    m = /^transient coupled seed (\d+): edge (\S+) steps (\d+) q (\S+) dp (\S+) R (\S+) residual (\S+) t (\S+)$/.exec(line);
    if (m) {
      upsertEdge({
        edge: m[2], q: Number(m[4]), dp: Number(m[5]), r: Number(m[6]),
        iterations: null, residual: Number(m[7]), sweeps: null,
        steps: Number(m[3]), t: Number(m[8]),
      });
      continue;
    }
    // Multi-edge transient final ledger: `transient coupled start <label> edge
    // <name> name <name> q .. dp .. R .. residual .. M ..` (one per edge).
    m = /^transient coupled start \S+ edge (\S+) name (\S+) q (\S+) dp (\S+) R (\S+) residual (\S+)/.exec(line);
    if (m) {
      upsertEdge({
        edge: m[1], q: Number(m[3]), dp: Number(m[4]), r: Number(m[5]),
        iterations: null, residual: Number(m[6]), sweeps: null,
      });
      continue;
    }
    m = /^nodes step (\d+): (.*)$/.exec(line);
    if (m) {
      const toks = m[2].trim().split(/\s+/);
      const nodes = [];
      for (let i = 0; i + 1 < toks.length; i += 2) nodes.push({ name: toks[i], p: Number(toks[i + 1]) });
      if (nodes.length) result.nodes = nodes; // last layer wins
      continue;
    }
    m = /^pipes step (\d+): (.*)$/.exec(line);
    if (m) {
      const toks = m[2].trim().split(/\s+/);
      const pipes = [];
      for (let i = 0; i + 1 < toks.length; i += 2) pipes.push({ name: toks[i], q: Number(toks[i + 1]) });
      if (pipes.length) result.pipes = pipes; // last layer wins
      continue;
    }
    m = /^interface seed (\S+) iter (\d+) (.*)$/.exec(line);
    if (m) {
      const rest = m[3];
      const grab = (key) => {
        const a = after(rest, `${key} `);
        return a ? Number(a.split(/\s+/)[0]) : NaN;
      };
      result.interfaces.push({
        seed: Number(m[1]),
        iteration: Number(m[2]),
        q: grab('q'),
        // §5.428: the kernel's interface line books the partner's reported drop
        // as `dpBlock` (the bare `dp` is only on the settled/solved lines), so
        // reading `dp` returned NaN and the steady convergence curve drew dp→—.
        // Read dpBlock, fall back to dp so a fixture in either spelling parses.
        dp: (() => { const v = grab('dpBlock'); return Number.isFinite(v) ? v : grab('dp'); })(),
        resistance: grab('R'),
      });
    }
  }
  return result;
}

// ---------------------------------------------------------------------------
// ASCII .vtu field reader (cf::fvm::VtkWriter output)
// ---------------------------------------------------------------------------

/**
 * Parse an ASCII .vtu written by VtkWriter: points (x y z), polygonal
 * connectivity + offsets, and the cell data arrays. U (3 comps) and p keep
 * their legacy `cellU` / `cellP` slots; every other scalar the solver wrote
 * (T, alpha, nut, ...) lands in `scalars` by field name. A VTU that carries
 * none of U/p still parses its geometry. Returns null when the text is not a
 * readable VTU.
 */
export function parseVtu(text) {
  try {
    const ptsMatch = /<DataArray type="Float64" NumberOfComponents="3" format="ascii">\s*([\s\S]*?)<\/DataArray>/.exec(text);
    if (!ptsMatch) return null;
    const coords = ptsMatch[1].trim().split(/\s+/).map(Number);
    const points = [];
    for (let i = 0; i + 2 < coords.length; i += 3) {
      points.push({ x: coords[i], y: coords[i + 1], z: coords[i + 2] });
    }

    const connMatch = /Name="connectivity" format="ascii">\s*([\s\S]*?)<\/DataArray>/.exec(text);
    const offMatch = /Name="offsets" format="ascii">\s*([\s\S]*?)<\/DataArray>/.exec(text);
    if (!connMatch || !offMatch) return null;
    const conn = connMatch[1].trim().split(/\s+/).map(Number);
    const offsets = offMatch[1].trim().split(/\s+/).map(Number);
    // VtkWriter's faces array is nested: per cell [nFaces, nPts, ids..., ...].
    // It is optional for field display but required for report definitions
    // (surface/volume integrals), so parse it when present.
    const faceMatch = /Name="faces" format="ascii">\s*([\s\S]*?)<\/DataArray>/.exec(text);
    const faceData = faceMatch ? faceMatch[1].trim().split(/\s+/).map(Number) : [];

    // Every CellData array by name: scalars -> number[], 3-component vectors
    // -> number[][]. Only fields the solver actually wrote appear here; no
    // placeholder arrays are invented for missing fields.
    const scalars = {};
    const vectors = {};
    const cellDataBlock = /<CellData>([\s\S]*?)<\/CellData>/.exec(text);
    if (cellDataBlock) {
      const arrRe = /<DataArray[^>]*Name="([^"]+)"([^>]*)>\s*([\s\S]*?)<\/DataArray>/g;
      let am;
      while ((am = arrRe.exec(cellDataBlock[1])) !== null) {
        const name = am[1];
        const comps = /NumberOfComponents="(\d+)"/.exec(am[2]);
        const nComp = comps ? Number(comps[1]) : 1;
        const vals = am[3].trim().split(/\s+/).map(Number);
        if (nComp === 3) {
          const rows = [];
          for (let k = 0; k + 2 < vals.length; k += 3) rows.push([vals[k], vals[k + 1], vals[k + 2]]);
          vectors[name] = rows;
        } else {
          scalars[name] = vals;
        }
      }
    }

    const U = vectors.U || [];
    const p = scalars.p || [];

    const cells = [];
    const cellFaces = [];
    let prev = 0;
    let k = 0;
    let fi = 0;
    const cellU = [];
    const cellP = [];
    for (const o of offsets) {
      const vids = conn.slice(prev, o);
      prev = o;
      cells.push(vids);
      if (faceData.length) {
        const rings = [];
        const nf = faceData[fi++] || 0;
        for (let f = 0; f < nf; f += 1) {
          const nv = faceData[fi++] || 0;
          rings.push(faceData.slice(fi, fi + nv));
          fi += nv;
        }
        cellFaces.push(rings);
      }
      cellU.push(U[k] || [0, 0, 0]);
      cellP.push(p.length > k ? p[k] : 0);
      k += 1;
    }
    return { points, cells, cellFaces, cellU, cellP, scalars, vectors };
  } catch (_) {
    return null;
  }
}

/** Cell centroid from vertex list. */
export function cellCentroid(points, vids) {
  let x = 0, y = 0, z = 0;
  for (const v of vids) {
    x += points[v].x;
    y += points[v].y;
    z += points[v].z;
  }
  const n = vids.length || 1;
  return { x: x / n, y: y / n, z: z / n };
}

/**
 * Streamlines through a cell-centred velocity field (U7 / §5.138). The cell
 * centres are bucketed into a uniform grid so each Euler step samples the
 * nearest cell in O(1) instead of scanning every cell; integration uses a
 * normalised direction and a fraction of the local cell size, and stops on
 * leaving the bounding box (one cell of slack), a vanishing velocity, a step
 * budget, or returning near the seed (closed recirculation). Pure so node
 * --test can assert straight-line and circular-field behaviour.
 */
export function traceStreamlines(points, cells, cellU, seeds, opts = {}) {
  if (!cells.length || !seeds.length) return [];
  const maxSteps = opts.maxSteps ?? 120;
  const stepScale = opts.stepScale ?? 0.2;
  const speedEps = opts.speedEps ?? 1e-12;
  const gridN = opts.gridN ?? 12;
  const centres = cells.map((vids) => cellCentroid(points, vids));
  let xlo = Infinity, ylo = Infinity, zlo = Infinity;
  let xhi = -Infinity, yhi = -Infinity, zhi = -Infinity;
  for (const c of centres) {
    xlo = Math.min(xlo, c.x); xhi = Math.max(xhi, c.x);
    ylo = Math.min(ylo, c.y); yhi = Math.max(yhi, c.y);
    zlo = Math.min(zlo, c.z); zhi = Math.max(zhi, c.z);
  }
  const hx = (xhi - xlo) / gridN || 1;
  const hy = (yhi - ylo) / gridN || 1;
  const hz = (zhi - zlo) / gridN || 1;
  const ds = stepScale * Math.min(hx, hy, hz);
  const ix = (x) => Math.max(0, Math.min(gridN - 1, Math.floor((x - xlo) / hx)));
  const iy = (y) => Math.max(0, Math.min(gridN - 1, Math.floor((y - ylo) / hy)));
  const iz = (z) => Math.max(0, Math.min(gridN - 1, Math.floor((z - zlo) / hz)));
  const buckets = new Map();
  centres.forEach((c, k) => {
    const key = ix(c.x) + gridN * (iy(c.y) + gridN * iz(c.z));
    if (!buckets.has(key)) buckets.set(key, []);
    buckets.get(key).push(k);
  });
  const nearest = (p) => {
    const bx = ix(p.x), by = iy(p.y), bz = iz(p.z);
    let best = -1, bestD = Infinity;
    for (let r = 0; r <= 3; r += 1) {
      for (let a = -r; a <= r; a += 1) for (let b = -r; b <= r; b += 1) for (let c = -r; c <= r; c += 1) {
        if (Math.max(Math.abs(a), Math.abs(b), Math.abs(c)) !== r) continue;
        const gx = bx + a, gy = by + b, gz = bz + c;
        if (gx < 0 || gy < 0 || gz < 0 || gx >= gridN || gy >= gridN || gz >= gridN) continue;
        for (const k of buckets.get(gx + gridN * (gy + gridN * gz)) || []) {
          const c0 = centres[k];
          const d = (c0.x - p.x) ** 2 + (c0.y - p.y) ** 2 + (c0.z - p.z) ** 2;
          if (d < bestD) { bestD = d; best = k; }
        }
      }
      if (best >= 0) break; // nearest bucket ring found; a nearer cell cannot be further out
    }
    return best;
  };

  const lines = [];
  for (const seed of seeds) {
    let p = { x: seed[0], y: seed[1], z: seed[2] };
    const line = [[p.x, p.y, p.z]];
    line.seedCell = -1;
    for (let step = 0; step < maxSteps; step += 1) {
      const k = nearest(p);
      if (k < 0) break;
      if (line.seedCell < 0) line.seedCell = k;
      const u = cellU[k] || [0, 0, 0];
      const mag = Math.hypot(u[0], u[1], u[2]);
      if (!Number.isFinite(mag) || mag <= speedEps) break;
      const f = ds / mag;
      const q = { x: p.x + u[0] * f, y: p.y + u[1] * f, z: p.z + u[2] * f };
      if (q.x < xlo - hx || q.x > xhi + hx || q.y < ylo - hy || q.y > yhi + hy
          || q.z < zlo - hz || q.z > zhi + hz) break;
      p = q;
      line.push([p.x, p.y, p.z]);
      if (step > 4 && Math.hypot(p.x - seed[0], p.y - seed[1], p.z - seed[2]) <= ds) break;
    }
    if (line.length > 1) lines.push(line);
  }
  return lines;
}

/** [min, max] of a numeric array (NaN-safe). */
export function fieldRange(values) {
  let lo = Infinity;
  let hi = -Infinity;
  for (const v of values) {
    if (!Number.isFinite(v)) continue;
    if (v < lo) lo = v;
    if (v > hi) hi = v;
  }
  if (lo === Infinity) return [0, 1];
  return [lo, hi];
}

/**
 * Classic CFD rainbow colormap: value in [min,max] -> css `rgb(...)`.
 * blue (low) -> cyan -> green -> yellow -> red (high).
 */
export function rainbowColor(value, min, max) {
  let t = max > min ? (value - min) / (max - min) : 0;
  t = Math.max(0, Math.min(1, t));
  const stops = [
    [0, 0, 114, 189],
    [0.25, 36, 192, 148],
    [0.5, 117, 205, 75],
    [0.75, 245, 200, 47],
    [1, 214, 47, 39],
  ];
  for (let i = 1; i < stops.length; i += 1) {
    if (t <= stops[i][0]) {
      const [t0, r0, g0, b0] = stops[i - 1];
      const [t1, r1, g1, b1] = stops[i];
      const f = (t - t0) / (t1 - t0 || 1);
      const r = Math.round(r0 + f * (r1 - r0));
      const g = Math.round(g0 + f * (g1 - g0));
      const b = Math.round(b0 + f * (b1 - b0));
      return `rgb(${r},${g},${b})`;
    }
  }
  return 'rgb(214,47,39)';
}

/** Newell's area vector of a planar vertex ring; |S| is the face area. */
export function areaVector(points, ring) {
  let nx = 0, ny = 0, nz = 0;
  for (let i = 0; i < ring.length; i += 1) {
    const a = points[ring[i]];
    const b = points[ring[(i + 1) % ring.length]];
    nx += (a.y - b.y) * (a.z + b.z);
    ny += (a.z - b.z) * (a.x + b.x);
    nz += (a.x - b.x) * (a.y + b.y);
  }
  return { x: nx / 2, y: ny / 2, z: nz / 2 };
}

/** Divergence-theorem cell volumes from the VTU face rings (U8 / §5.139). */
export function cellVolumes(points, cells, cellFaces) {
  if (!cellFaces || cellFaces.length !== cells.length) return null;
  return cells.map((vids, c) => {
    const centre = cellCentroid(points, vids);
    let vol = 0;
    for (const ring of cellFaces[c]) {
      if (ring.length < 3) continue;
      const s = areaVector(points, ring);
      const f = cellCentroid(points, ring);
      vol += Math.abs(s.x * (f.x - centre.x) + s.y * (f.y - centre.y)
        + s.z * (f.z - centre.z));
    }
    return vol / 3;
  });
}

/**
 * Evaluate report definitions against a parsed VTU field. Supported fields:
 * p, |U|, Ux/Uy/Uz; operations: volumeIntegral, volumeAverage, max, min,
 * flux (through a unit normal) and surfaceAverage (on the plane described by
 * `normal` and the fractional position along the field's projected extent).
 * All weights come from the mesh's own face geometry — no hardcoded cell size.
 */
export function evaluateReports(vtu, defs) {
  const volumes = cellVolumes(vtu.points, vtu.cells, vtu.cellFaces);
  const n = vtu.cells.length;
  const field = (name, c) => {
    if (name === 'p') return vtu.cellP[c];
    const u = vtu.cellU[c] || [0, 0, 0];
    if (name === '|U|') return Math.hypot(u[0], u[1], u[2]);
    if (name === 'Ux') return u[0];
    if (name === 'Uy') return u[1];
    if (name === 'Uz') return u[2];
    return NaN;
  };
  return defs.map((def) => {
    let value = NaN;
    if (def.op === 'volumeIntegral' || def.op === 'volumeAverage') {
      if (!volumes) return { name: def.name, value: NaN, error: 'VTU has no faces array' };
      let num = 0, den = 0;
      for (let c = 0; c < n; c += 1) {
        const v = field(def.field, c);
        if (!Number.isFinite(v)) continue;
        num += v * volumes[c];
        den += volumes[c];
      }
      value = def.op === 'volumeIntegral' ? num : (den > 0 ? num / den : NaN);
    } else if (def.op === 'max' || def.op === 'min') {
      const vals = [];
      for (let c = 0; c < n; c += 1) {
        const v = field(def.field, c);
        if (Number.isFinite(v)) vals.push(v);
      }
      value = vals.length ? (def.op === 'max' ? Math.max(...vals) : Math.min(...vals)) : NaN;
    } else if (def.op === 'flux' || def.op === 'surfaceAverage') {
      if (!volumes || !vtu.cellFaces) {
        return { name: def.name, value: NaN, error: 'VTU has no faces array' };
      }
      const nv = def.normal || [1, 0, 0];
      const len = Math.hypot(nv[0], nv[1], nv[2]) || 1;
      const nx = nv[0] / len, ny = nv[1] / len, nz = nv[2] / len;
      // plane position from the FACE-centre projection extent, so frac=0/1
      // select the true boundary face layer even in a one-cell-thick mesh
      let lo = Infinity, hi = -Infinity;
      for (const rings of vtu.cellFaces) for (const ring of rings) {
        if (ring.length < 3) continue;
        const f = cellCentroid(vtu.points, ring);
        const p = f.x * nx + f.y * ny + f.z * nz;
        lo = Math.min(lo, p); hi = Math.max(hi, p);
      }
      const target = lo + (def.frac ?? 0.5) * (hi - lo || 1);
      let num = 0, den = 0;
      for (let c = 0; c < n; c += 1) {
        for (const ring of vtu.cellFaces[c]) {
          if (ring.length < 3) continue;
          const s = areaVector(vtu.points, ring);
          const projected = s.x * nx + s.y * ny + s.z * nz;
          if (Math.abs(projected) < 1e-14) continue;
          const f = cellCentroid(vtu.points, ring);
          const fp = f.x * nx + f.y * ny + f.z * nz;
          const tol = Math.cbrt(volumes[c]) * 0.3;
          if (Math.abs(fp - target) > tol) continue;
          const w = Math.abs(projected);
          if (def.op === 'flux') {
            const u = vtu.cellU[c] || [0, 0, 0];
            num += (u[0] * nx + u[1] * ny + u[2] * nz) * w;
            den += 1;
          } else {
            const v = field(def.field, c);
            if (!Number.isFinite(v)) continue;
            num += v * w;
            den += w;
          }
        }
      }
      value = def.op === 'flux' ? num : (den > 0 ? num / den : NaN);
    }
    return { name: def.name, value, error: null };
  });
}

/** Report history -> CSV text (one row per recorded field update). */
export function reportsToCsv(history, defs) {
  const header = ['step', ...defs.map((d) => d.name)].join(',');
  const rows = history.map((h, i) => [i + 1, ...defs.map((d) => {
    const v = h[d.name];
    return Number.isFinite(v) ? String(v) : '';
  })].join(','));
  return [header, ...rows].join('\n') + '\n';
}

/**
 * Log panel line classifier: returns 'error' | 'warn' | 'ok' | 'info'.
 * Kernel-facing keywords only - no invented vocabulary.
 */
export function classifyLogLine(line) {
  const l = line.toLowerCase();
  if (l.includes('error') || l.includes('fatal') || l.includes('failed') || l.includes('nan')) {
    return 'error';
  }
  if (l.includes('warn') || l.includes('not converged')) return 'warn';
  if (l.includes('converged') || l.includes('solved') || l.includes('ok:')) return 'ok';
  return 'info';
}

// ---------------------------------------------------------------------------
// Engine stdout parsers (JS mirrors of the Rust run_case / run_transient_text
// parsers) - the job-based runs stream raw text, so the workspace parses it.
// ---------------------------------------------------------------------------

/** Parse chflow-1d-steady stdout: "node NAME p V", "pipe NAME Q v Re f dp"
 * plus the multiphase/thermal readout tokens (`HL`, `regime`, `oRegime`,
 * `T`), and "steady solved: iterations=N residual=R (converged)". Missing
 * readout fields stay `null` (rendered as "—"), never a disguised 0. */
export function parseSteadyOutput(out) {
  const summary = { nodes: [], pipes: [], iterations: 0, residual: 0, converged: false };
  for (const raw of out.split('\n')) {
    const line = raw.trim().replace('[chflow] ', '').trim();
    if (!line) continue;
    let m = /^node (\S+) p (\S+)$/.exec(line);
    if (m) {
      summary.nodes.push({ name: m[1], p: Number(m[2]) });
      continue;
    }
    if (line.startsWith('pipe ')) {
      const toks = line.slice(5).trim().split(/\s+/);
      if (!toks.length) continue;
      const grab = (key) => {
        const i = toks.indexOf(key);
        return i >= 0 && i + 1 < toks.length ? toks[i + 1] : null;
      };
      const num = (key) => {
        const v = grab(key);
        return v === null ? null : Number(v);
      };
      const numOr0 = (key) => {
        const v = num(key);
        return v === null ? 0 : v;
      };
      const pipe = {
        name: toks[0],
        q: numOr0('Q'),
        v: numOr0('v'),
        dp: numOr0('dp'),
        re: num('Re'),
        holdup: num('HL'),
        regime: grab('regime'),
        regimeOutlet: grab('oRegime'),
        temperature: num('T'),
      };
      summary.pipes.push(pipe);
      continue;
    }
    if (line.includes('steady solved:')) {
      const it = /iterations=(\d+)/.exec(line);
      const res = /residual=(\S+)/.exec(line);
      summary.iterations = it ? Number(it[1]) : 0;
      summary.residual = res ? Number(res[1]) : 0;
      summary.converged = line.includes('(converged)');
    }
  }
  return summary;
}

/** Parse chflow-1d-transient stdout into a time-ordered series (same shape
 * as the Rust parse_transient_output: per sample name->value maps). */
export function parseTransientOutput(out) {
  const series = {
    nodeNames: [], pipeNames: [], dt: 0, endTime: 0, steps: 0, samples: [],
    // §5.185: reservoirs declared by `reservoir{}` print one line per frame;
    // a case without them never fills these, so the well-control panel hides.
    reservoirNames: [],
    // increment 5c-2 (ctrlout): controllers whose OLGA output surface the
    // run printed. A case without a modern controller never fills these.
    ctrlNames: [],
    // increment 5c-3 (pigout): pigs whose OLGA Pig-group output surface the
    // run printed. A case without a declared pig never fills these.
    pigNames: [],
    // increment 5c-4 (tracerout): `pipe:slot` keys whose OLGA Tracer-group
    // output surface the run printed, and each key's declared species name.
    tracerKeys: [],
    tracerSpecies: {},
    // increment 5c-5 (valveout): pipes whose OLGA Valve-group output surface
    // the run printed. A case without a base valve never fills these.
    valveNames: [],
    // increment 5c-6 (leakout): pipes whose OLGA Leak-group output surface
    // the run printed. A case without a leak never fills these.
    leakNames: [],
    // increment 5c-7 (pumpout): pipes whose OLGA Pump-group output surface
    // the run printed. A case without an esp never fills these.
    pumpNames: [],
    // increment 5c-8 (wellout): reservoirs whose OLGA Well-group output
    // surface the run printed. A case without a reservoir never fills these.
    wellNames: [],
    // increment 5c-9 (nodeout): reservoirs whose OLGA Node-group output
    // surface the run printed. A case without a reservoir never fills these.
    nodeOutNames: [],
    // increment 5c-10 (branchout): pipes whose OLGA Branch-group output
    // surface the run printed (every pipe prints).
    branchNames: [],
    // increment 5c-11 (volumeout): nodes whose OLGA Volume-group output
    // surface the run printed (every node prints).
    volNames: [],
    // increment 5c-12 (sourceout): sources whose OLGA Source-group output
    // surface the run printed. A case without sources never fills these.
    srcNames: [],
    // 5.475 (G1): jet pumps whose OLGA Jet-pump output surface the run printed.
    jetNames: [],
  };
  let cur = null;
  for (const raw of out.split('\n')) {
    const line = raw.trim().replace('[chflow] ', '').trim();
    if (!line) continue;
    if (line.startsWith('transient:')) {
      const dt = /dt=(\S+)/.exec(line);
      const end = /endTime=(\S+)/.exec(line);
      series.dt = dt ? Number(dt[1]) : 0;
      series.endTime = end ? Number(end[1]) : 0;
      continue;
    }
    if (line.startsWith('t ')) {
      if (cur) series.samples.push(cur);
      const t = Number(line.slice(2).trim().split(/\s+/)[0]);
      cur = Number.isFinite(t)
        ? { t, pressure: {}, alpha: {}, hydrate: {}, flow: {}, reservoir: {},
            ctrl: {}, pig: {}, tracer: {}, valve: {}, leak: {}, pump: {},
            well: {}, nodeOut: {}, branch: {}, vol: {}, src: {}, jet: {},
            global: {} }
        : null;
      continue;
    }
    let m = /^node (\S+) p (\S+) alpha (\S+) hydrate (\S+)$/.exec(line);
    if (m && cur) {
      if (!series.nodeNames.includes(m[1])) series.nodeNames.push(m[1]);
      cur.pressure[m[1]] = Number(m[2]);
      cur.alpha[m[1]] = Number(m[3]);
      cur.hydrate[m[1]] = Number(m[4]);
      continue;
    }
    // §5.185 well control: `reservoir <name> node <n> q … gasq … vol … gasvol
    // … ub … dp … killmud … sidpp …` — the whole tail is copied by name so a
    // later key cannot silently shift the earlier ones.
    m = /^reservoir (\S+) node (\S+) q (\S+) gasq (\S+) vol (\S+) gasvol (\S+) ub (\d+) dp (\S+) killmud (\S+) sidpp (\S+)$/
      .exec(line);
    if (m && cur) {
      if (!series.reservoirNames.includes(m[1])) series.reservoirNames.push(m[1]);
      cur.reservoir[m[1]] = {
        name: m[1],
        node: m[2],
        q: Number(m[3]),
        gasq: Number(m[4]),
        vol: Number(m[5]),
        gasvol: Number(m[6]),
        underbalanced: Number(m[7]) !== 0,
        dp: Number(m[8]),
        killMudWeight: Number(m[9]),
        sidpp: Number(m[10]),
      };
      continue;
    }
    m = /^pipe (\S+) Q (\S+)$/.exec(line);
    if (m && cur) {
      if (!series.pipeNames.includes(m[1])) series.pipeNames.push(m[1]);
      cur.flow[m[1]] = Number(m[2]);
      continue;
    }
    // increment 5c-2 (ctrlout): the controller readout lines, keyed by the
    // OLGA Controller group's variable names (output_variables.json). The
    // opening line carries CONTR (+ the ESD trip witness, kept as TRIPPED for
    // the panel), the cascade's sent line carries SETPOINT, and the ctrlOut
    // line carries the rest of the surface. Merged per controller name so the
    // three lines of one frame compose one sample entry.
    m = /^ctrl (\S+) opening (\S+) tripped (\d+)$/.exec(line);
    if (m && cur) {
      if (!series.ctrlNames.includes(m[1])) series.ctrlNames.push(m[1]);
      cur.ctrl[m[1]] = Object.assign(cur.ctrl[m[1]] || {},
        { CONTR: Number(m[2]), TRIPPED: Number(m[3]) });
      continue;
    }
    m = /^ctrl (\S+) sent (\S+)$/.exec(line);
    if (m && cur) {
      if (!series.ctrlNames.includes(m[1])) series.ctrlNames.push(m[1]);
      cur.ctrl[m[1]] = Object.assign(cur.ctrl[m[1]] || {},
        { SETPOINT: Number(m[2]) });
      continue;
    }
    m = /^ctrlOut (\S+) measvar (\S+) pmcas (\S+) setpvar (\S+) errvar (\S+) intgvar (\S+) saturated (\d+) ratelimited (\d+) activated (\d+) mode (\d+)$/
      .exec(line);
    if (m && cur) {
      if (!series.ctrlNames.includes(m[1])) series.ctrlNames.push(m[1]);
      cur.ctrl[m[1]] = Object.assign(cur.ctrl[m[1]] || {}, {
        MEASVAR: Number(m[2]),
        PMCAS: Number(m[3]),
        SETPVAR: Number(m[4]),
        ERRVAR: Number(m[5]),
        INTGVAR: Number(m[6]),
        SATURATED: Number(m[7]),
        RATELIMITED: Number(m[8]),
        ACTIVATED: Number(m[9]),
        MODE: Number(m[10]),
      });
      continue;
    }
    // increment 5c-3 (pigout): the Pig group readout line, keyed by the OLGA
    // variable names of output_variables.json (group=Pig). The kinematic pig
    // carries DPPIG 0 with DYNAMIC false -- the honest boundary, not a zero
    // measurement.
    m = /^pigOut (\S+) zpig (\S+) zzpig (\S+) upig (\S+) upigavrg (\S+) remdist (\S+) remtime (\S+) tlaunched (\S+) status (\d+) mass (\S+) dp (\S+) dyn (\d+)$/
      .exec(line);
    if (m && cur) {
      if (!series.pigNames.includes(m[1])) series.pigNames.push(m[1]);
      cur.pig[m[1]] = {
        ZPIG: Number(m[2]),
        ZZPIG: Number(m[3]),
        UPIG: Number(m[4]),
        UPIG_AVRG: Number(m[5]),
        REMDIST: Number(m[6]),
        REMTIME_AVRG: Number(m[7]),
        TSINCELAUNCH: Number(m[8]),
        PIGSTA: Number(m[9]),
        PIGM: Number(m[10]),
        DPPIG: Number(m[11]),
        DYNAMIC: Number(m[12]),
      };
      continue;
    }
    // increment 5c-4 (tracerout): the Tracer age group readout line, keyed by
    // `pipe:slot`. CONCTRACER is the unified single-carrier name (OLGA splits
    // it by carrier phase; a single-phase network has exactly one carrier).
    m = /^tracerOut (\S+) (\d+) (\S+) conc (\S+) age (\S+) mass (\S+) rate (\S+)$/
      .exec(line);
    if (m && cur) {
      const key = `${m[1]}:${m[2]}`;
      if (!series.tracerKeys.includes(key)) series.tracerKeys.push(key);
      series.tracerSpecies[key] = m[3];
      cur.tracer[key] = {
        CONCTRACER: Number(m[4]),
        AGETRACER: Number(m[5]),
        MTRACER: Number(m[6]),
        GTTRACER: Number(m[7]),
      };
      continue;
    }
    // increment 5c-5 (valveout): the Valve group readout line, keyed by the
    // OLGA variable names of output_variables.json (group=Valve). KV is the
    // kernel's own reading of valve position -- the effective loss coefficient
    // K(t) the committed row used (OLGA prices opening/Cv instead; the
    // conversion is a recorded boundary, not a fake).
    m = /^valveOut (\S+) kv (\S+) gvalve (\S+) valvdp (\S+) uvalve (\S+) pvalve (\S+) arch (\S+)$/
      .exec(line);
    if (m && cur) {
      if (!series.valveNames.includes(m[1])) series.valveNames.push(m[1]);
      cur.valve[m[1]] = {
        KV: Number(m[2]),
        GVALVE: Number(m[3]),
        VALVDP: Number(m[4]),
        UVALVE: Number(m[5]),
        PVALVE: Number(m[6]),
        ARCH: Number(m[7]),
      };
      continue;
    }
    // increment 5c-6 (leakout): the Leak group readout line, keyed by the
    // OLGA variable names of output_variables.json (group=Leak). LMLEAK is
    // the march's running discharged-mass total; the rest is the orifice law
    // re-read on the committed state.
    m = /^leakOut (\S+) lmlkg (\S+) gtleak (\S+) qtleak (\S+) ptleak (\S+) wlleak (\S+)$/
      .exec(line);
    if (m && cur) {
      if (!series.leakNames.includes(m[1])) series.leakNames.push(m[1]);
      cur.leak[m[1]] = {
        LMLEAK: Number(m[2]),
        GTLEAK: Number(m[3]),
        QTLKEX: Number(m[4]),
        PTLEAK: Number(m[5]),
        WLLEAK: Number(m[6]),
      };
      continue;
    }
    // increment 5c-7 (pumpout): the Pump group readout line, keyed by the
    // OLGA variable names of output_variables.json (group=Pump). PUMPSPEED is
    // the kernel's own N/Nref reading (OLGA reports RPM; the reference-speed
    // conversion is a recorded boundary, not a fake).
    m = /^pumpOut (\S+) pumpspeed (\S+) pumphead (\S+) pumpdp (\S+) pumpqt (\S+) pumpgt (\S+) pumphp (\S+)$/
      .exec(line);
    if (m && cur) {
      if (!series.pumpNames.includes(m[1])) series.pumpNames.push(m[1]);
      cur.pump[m[1]] = {
        PUMPSPEED: Number(m[2]),
        PUMPHEAD: Number(m[3]),
        PUMPDP: Number(m[4]),
        PUMPQT: Number(m[5]),
        PUMPGT: Number(m[6]),
        PUMPHP: Number(m[7]),
      };
      continue;
    }
    // increment 5c-8 (wellout): the Well group readout line, keyed by the
    // OLGA variable names of output_variables.json (group=Well). The phase
    // split is the declared sandface gasFraction the march injected with --
    // not a computed flash (a recorded boundary). The node link stays on the
    // existing `reservoir` line's record; only numbers enter the series map.
    m = /^wellOut (\S+) node (\S+) ptres (\S+) gtwell (\S+) cggwell (\S+) glwell (\S+)$/
      .exec(line);
    if (m && cur) {
      if (!series.wellNames.includes(m[1])) series.wellNames.push(m[1]);
      cur.well[m[1]] = {
        PTRES: Number(m[3]),
        GTWELL: Number(m[4]),
        CGGWELL: Number(m[5]),
        GLWELL: Number(m[6]),
      };
      continue;
    }
    // increment 5c-9 (nodeout): the OLGA Node group readout line, keyed by
    // the OLGA variable names of output_variables.json (group=Node). The
    // derivative family is the PI law's closed-form slope at the committed
    // state -- the same numbers, re-derived, no new latch.
    m = /^nodeOut (\S+) node (\S+) ptbou (\S+) gtbou (\S+) ggbou (\S+) glthlbou (\S+) dggdpb (\S+) dglthldpb (\S+) dpbdgg (\S+) dpbdglthl (\S+)$/
      .exec(line);
    if (m && cur) {
      if (!series.nodeOutNames.includes(m[1])) series.nodeOutNames.push(m[1]);
      cur.nodeOut[m[1]] = {
        PTBOU: Number(m[3]),
        GTBOU: Number(m[4]),
        GGBOU: Number(m[5]),
        GLTHLBOU: Number(m[6]),
        DGGDPB: Number(m[7]),
        DGLTHLDPB: Number(m[8]),
        DPBDGG: Number(m[9]),
        DPBDGLTHL: Number(m[10]),
      };
      continue;
    }
    // increment 5c-10 (branchout): the OLGA Branch group readout line, keyed
    // by the OLGA variable names of output_variables.json (group=Branch).
    // The drop family is the committed momentum row's own terms re-read.
    m = /^branchOut (\S+) dpbr (\S+) dpfbr (\S+) dpgbr (\S+) dpabr (\S+) meanptbrct (\S+) totrho (\S+) totmass (\S+)$/
      .exec(line);
    if (m && cur) {
      if (!series.branchNames.includes(m[1])) series.branchNames.push(m[1]);
      cur.branch[m[1]] = {
        DPBR: Number(m[2]),
        DPFBR: Number(m[3]),
        DPGBR: Number(m[4]),
        DPABR: Number(m[5]),
        MEANPTBRCT: Number(m[6]),
        TOTRHO: Number(m[7]),
        TOTMASS: Number(m[8]),
      };
      continue;
    }
    // increment 5c-11 (volumeout): the OLGA Volume group readout line, keyed
    // by the OLGA variable names of output_variables.json (group=Volume).
    // HOL is the node's own alpha; AL = 1 - HOL - BEHYD closes to one.
    m = /^volumeOut (\S+) volume (\S+) hol (\S+) behyd (\S+) al (\S+)$/
      .exec(line);
    if (m && cur) {
      if (!series.volNames.includes(m[1])) series.volNames.push(m[1]);
      cur.vol[m[1]] = {
        VOLUME: Number(m[2]),
        HOL: Number(m[3]),
        BEHYD: Number(m[4]),
        AL: Number(m[5]),
      };
      continue;
    }
    // increment 5c-12 (sourceout): the OLGA Source group readout line, keyed
    // by the OLGA variable names of output_variables.json (group=Source); Q
    // is the declared schedule's rate echo. GTSOUR = GLSOUR + CGGSOUR closes.
    m = /^sourceOut (\S+) node (\S+) q (\S+) gtsour (\S+) glsour (\S+) cggsour (\S+) ptsour (\S+)$/
      .exec(line);
    if (m && cur) {
      if (!series.srcNames.includes(m[1])) series.srcNames.push(m[1]);
      cur.src[m[1]] = {
        NODE: m[2],
        Q: Number(m[3]),
        GTSOUR: Number(m[4]),
        GLSOUR: Number(m[5]),
        CGGSOUR: Number(m[6]),
        PTSOUR: Number(m[7]),
      };
      continue;
    }
    // 5.475 (G1): the OLGA Jet pump group readout line, keyed by the group's
    // variable names plus the kernel card's own flowRatio/headRatio/
    // efficiency. The tail is name/value pairs so every emitted variable is
    // carried without a positional shift.
    m = /^jetPumpOut (\S+) (.*)$/.exec(line);
    if (m && cur) {
      if (!series.jetNames.includes(m[1])) series.jetNames.push(m[1]);
      const rec = {};
      const toks = m[2].trim().split(/\s+/).filter(Boolean);
      for (let i = 0; i + 1 < toks.length; i += 2) {
        const v = Number(toks[i + 1]);
        if (Number.isFinite(v)) rec[toks[i]] = v;
      }
      cur.jet[m[1]] = rec;
      continue;
    }
    // 5.475 (G2): the OLGA Global group honest subset, one `globalOut` line
    // per frame, name/value pairs.
    m = /^globalOut (.*)$/.exec(line);
    if (m && cur) {
      const rec = {};
      const toks = m[1].trim().split(/\s+/).filter(Boolean);
      for (let i = 0; i + 1 < toks.length; i += 2) {
        const v = Number(toks[i + 1]);
        if (Number.isFinite(v)) rec[toks[i]] = v;
      }
      cur.global = rec;
      continue;
    }
    if (line.startsWith('transient solved:')) {
      const st = /steps=(\d+)/.exec(line);
      series.steps = st ? Number(st[1]) : 0;
    }
  }
  if (cur) series.samples.push(cur);
  return series;
}

/**
 * Extract the fields the drag editor model keeps (fluid, time controls and
 * per-pipe geometry) from a case dictionary, so applying a dict rebuilds a
 * FAITHFUL model instead of silently defaulting geometry. Pure.
 */
export function extractCaseDetails(text) {
  const details = {
    fluid: null,
    time: null,
    pipes: {}, // name -> { length, diameter, roughness, elevation }
  };

  const grabKv = (body) => {
    // §5.304b: strip // line comments BEFORE splitting on ';' — a tail
    // comment otherwise swallows the next key of the following line.
    const clean = body.split('\n').map((l) => l.split('//')[0]).join('\n');
    const kv = {};
    for (const stmt of clean.split(';')) {
      const t = stmt.replace(/^[\s#]+/, '').trim();
      if (!t) continue;
      const parts = t.split(/\s+/);
      kv[parts[0]] = parts.slice(1).join(' ');
    }
    return kv;
  };

  // §5.304b: the fluid block may carry a NESTED blackoil{} sub-block (the
  // multiphase template); a single-depth regex silently drops it, so scan
  // balanced braces and split the sub-block off.
  let fluid = null;
  {
    const m = /\bfluid\s*\{/.exec(text);
    if (m) {
      let depth = 1;
      let i = m.index + m[0].length;
      while (i < text.length && depth > 0) {
        if (text[i] === '{') depth++;
        else if (text[i] === '}') depth--;
        i++;
      }
      if (depth === 0) fluid = text.slice(m.index + m[0].length, i - 1);
    }
  }
  if (fluid) {
    const kv = grabKv(fluid.replace(/blackoil\s*\{[^{}]*\}/, ' '));
    const sub = /blackoil\s*\{([^{}]*)\}/.exec(fluid);
    details.fluid = {
      rho: Number(kv.rho),
      mu: Number(kv.mu),
    };
    if (sub) {
      const bk = grabKv(sub[1]);
      details.fluid.blackoil = {
        gasGravity: Number(bk.gasGravity),
        oilDensity: Number(bk.oilDensity),
        gor: Number(bk.gor),
        waterCut: Number(bk.waterCut),
        temperature: Number(bk.temperature),
        surfaceTension: Number(bk.surfaceTension),
      };
    }
  }
  const time = /\btime\s*\{([^}]*)\}/.exec(text);
  if (time) {
    const kv = grabKv(time[1]);
    details.time = {
      dt: Number(kv.dt),
      endTime: Number(kv.endTime),
      reportEvery: Math.round(Number(kv.reportEvery || 1)),
    };
  }

  // pipe entries wherever they appear: NAME { from X; to Y; length ...; }.
  // Bodies may carry NESTED sub-blocks (controllers / leak / tracerInjection
  // and the thermal insulation): a single-depth regex silently DROPS the whole
  // pipe, so scan balanced braces, split the sub-blocks off, and require the
  // flat remainder to be brace-free with `from` — the section headers
  // (`pipes {`) keep entry braces after one strip pass and are refused.
  const blockStart = /([A-Za-z_]\w*)\s*\{/g;
  for (const m of text.matchAll(blockStart)) {
    let depth = 1;
    let i = m.index + m[0].length;
    while (i < text.length && depth > 0) {
      if (text[i] === '{') depth++;
      else if (text[i] === '}') depth--;
      i++;
    }
    if (depth !== 0) continue;
    const body = text.slice(m.index + m[0].length, i - 1);
    const subs = {};
    const flat = body.replace(/([A-Za-z_]\w*)\s*\{([^{}]*)\}/g,
      (mm, sub, subBody) => { subs[sub] = subBody; return ' '; });
    if (/[{}]/.test(flat) || !/\bfrom\b/.test(flat)) continue;
    const kv = grabKv(flat);
    if (kv.from === undefined) continue;
    const rec = {
      length: kv.length !== undefined ? Number(kv.length) : 1000,
      diameter: kv.diameter !== undefined ? Number(kv.diameter) : 0.05,
      roughness: kv.roughness !== undefined ? Number(kv.roughness) : 0,
      elevation: kv.elevation !== undefined ? Number(kv.elevation) : 0,
      // §5.306: per-pipe holdup-correlation / flow-pattern / rheology keys
      // round-trip into the model (inverse of editor.js pipeCorrelationFields;
      // defaults mirror network.cpp: correlation '' = BB, flowPattern -1).
      correlation: kv.correlation !== undefined
        ? String(kv.correlation).trim() : '',
      flowPattern: kv.flowPattern !== undefined
        ? Number(kv.flowPattern) : -1,
      flowPatternMap: kv.flowPatternMap !== undefined
        ? String(kv.flowPatternMap).trim() : '',
      flowIndex: kv.flowIndex !== undefined ? Number(kv.flowIndex) : 0,
      consistency: kv.consistency !== undefined
        ? Number(kv.consistency) : 0,
      hbGriffith: kv.hbGriffith !== undefined
        ? String(kv.hbGriffith).trim() : '',
      yieldStress: kv.yieldStress !== undefined
        ? Number(kv.yieldStress) : 0,
      // Inline equipment (network.cpp pipe keys + E4 device families).
      // The registry is shared with editor.js serialization so all three
      // sides (parse / serialize / extract) stay in lockstep. 0 = absent.
      // `tracerInjection` is the exception: it carries the tracer NAME, so
      // it round-trips as a string with '' = absent. `controllerOpenMode`
      // likewise stays a string ('above' | 'below').
      ...Object.fromEntries(
        ALL_DEVICE_FIELDS.map((k) => {
          if (TRACER_FIELDS.includes(k)) return [k, kv[k] !== undefined ? kv[k] : ''];
          if (CONTROLLER_STRING_FIELDS.includes(k)) return [k, kv[k] !== undefined ? String(kv[k]) : 0];
          if (PUMP_MAP_LIST_FIELDS.includes(k)) {
            // 泵图列表键只在顶层块里，管条目平铺时归一为串（缺 = ''）。
            return [k, kv[k] !== undefined ? normalizeNumList(kv[k]) : ''];
          }
          return [k, kv[k] !== undefined ? Number(kv[k]) : 0];
        }),
      ),
    };
    // Nested kernel grammar -> the flat model keys (inverse of the emitters).
    if (subs.valveClose) {
      // §5.328: `valveClose { start; end; closedK; }` — transient what-if
      // sweep target (关阀开始/结束/关闭阻力). Absent block => 0 = not set.
      const vd = grabKv(subs.valveClose);
      rec.valveCloseStart = vd.start !== undefined ? Number(vd.start) : 0;
      rec.valveCloseEnd = vd.end !== undefined ? Number(vd.end) : 0;
      rec.closedK = vd.closedK !== undefined ? Number(vd.closedK) : 0;
    }
    if (subs.controllers) {
      const cd = grabKv(subs.controllers);
      rec.controllerType = CONTROLLER_WORD_TYPES[String(cd.type || '').trim()] || 0;
      rec.controllerKp = cd.kp !== undefined ? Number(cd.kp) : 0;
      rec.controllerKi = cd.ki !== undefined ? Number(cd.ki) : 0;
      rec.controllerKd = cd.kd !== undefined ? Number(cd.kd) : 0;
      rec.controllerSetpoint = cd.setpoint !== undefined ? Number(cd.setpoint) : 0;
      rec.controllerMode = cd.mode !== undefined ? Number(cd.mode) : 1;
      // OLGA 扩展键：缺省与内核一致（发射器只发非缺省，这里缺键即还缺省）。
      rec.controllerBias = cd.bias !== undefined ? Number(cd.bias) : 0;
      rec.controllerMinSignal = cd.minSignal !== undefined ? Number(cd.minSignal) : 0;
      rec.controllerMaxSignal = cd.maxSignal !== undefined ? Number(cd.maxSignal) : 1;
      rec.controllerMaxChange = cd.maxChange !== undefined ? Number(cd.maxChange) : 0.2;
      rec.controllerOpeningTime = cd.openingTime !== undefined ? Number(cd.openingTime) : 10;
      rec.controllerClosingTime = cd.closingTime !== undefined ? Number(cd.closingTime) : 10;
      rec.controllerManualOutput = cd.manualOutput !== undefined ? Number(cd.manualOutput) : 0;
      // 字符串回读：只有显式 'below' 才是 below，其余（含缺省）归 'above'。
      rec.controllerOpenMode = String(cd.openMode || '').trim() === 'below' ? 'below' : 'above';
      rec.controllerDelay = cd.delay !== undefined ? Number(cd.delay) : 0;
      rec.controllerReset = cd.reset !== undefined ? Number(cd.reset) : 0;
      // Increment 5b：信号族键回读（缺键即缺省，与发射器互逆）。
      rec.controllerSecondary = cd.secondary !== undefined
        ? String(cd.secondary).trim() : '';
      rec.controllerMinSetpoint = cd.minSetpoint !== undefined ? Number(cd.minSetpoint) : 0;
      rec.controllerMaxSetpoint = cd.maxSetpoint !== undefined ? Number(cd.maxSetpoint) : 0;
      rec.controllerHighFrom = cd.highFrom !== undefined
        ? String(cd.highFrom).trim() : '';
      rec.controllerLowFrom = cd.lowFrom !== undefined
        ? String(cd.lowFrom).trim() : '';
      rec.controllerInitialController =
        String(cd.initialController || '').trim() === 'low' ? 'low' : 'high';
      rec.controllerLowLimit = cd.lowLimit !== undefined ? Number(cd.lowLimit) : 0;
      rec.controllerHighLimit = cd.highLimit !== undefined ? Number(cd.highLimit) : 0;
      rec.controllerFunction = cd.function !== undefined
        ? String(cd.function).trim() : '';
      rec.controllerInput = cd.input !== undefined ? String(cd.input).trim() : '';
      rec.controllerMeasure =
        String(cd.measure || '').trim() === 'flow' ? 'flow' : 'pressure';
      // Increment 5c: PMCAS window (integer samples, absent = 0 = inert).
      rec.controllerPmcasWindow = cd.pmcas !== undefined
        ? Math.round(Number(cd.pmcas)) : 0;
      // Increment 5c: 末六员键回读(与发射器互逆;列表键剥掉圆括号再分数)。
      rec.controllerSelectionMode =
        String(cd.selectionMode || '').trim() === 'high' ? 'high' : 'low';
      rec.controllerAmp1 = cd.amp1 !== undefined ? Number(cd.amp1) : 0;
      rec.controllerAmp2 = cd.amp2 !== undefined ? Number(cd.amp2) : 0;
      rec.controllerNormRange = cd.normRange !== undefined
        ? Number(cd.normRange) : 0;
      rec.controllerRangeCheck =
        String(cd.rangeCheck || '').trim() === 'on' ? 'on' : 'off';
      const numList = (v) => (v === undefined ? []
        : String(v).replace(/[()]/g, '').trim().split(/\s+/)
          .filter(Boolean).map(Number).filter(Number.isFinite));
      rec.controllerTableX = numList(cd.tableX);
      rec.controllerTableY = numList(cd.tableY);
      rec.controllerRhoSurface = cd.rhoSurface !== undefined
        ? Number(cd.rhoSurface) : 0;
      rec.controllerOutputUnit = cd.outputUnit !== undefined
        ? String(cd.outputUnit).trim() : 'Sm3/s';
      rec.controllerCoefficients = numList(cd.coefficients);
    }
    if (subs.heatExchanger) {
      const hd = grabKv(subs.heatExchanger);
      const ht = String(hd.type || '').trim();
      rec.hxType = (ht === 'controlled' || ht === 'setpoint') ? ht : '';
      rec.hxCapacity = hd.capacity !== undefined ? Number(hd.capacity) : 0;
      rec.hxTemperature = hd.temperature !== undefined
        ? Number(hd.temperature) : 0;
      rec.hxPosition = hd.absPosition !== undefined ? Number(hd.absPosition) : 0;
    }
    if (subs.leak) {
      const ld = grabKv(subs.leak);
      rec.leakOn = ld.on !== undefined ? Number(ld.on) : 0;
      rec.leakDiameter = ld.diameter !== undefined ? Number(ld.diameter) : 0;
      rec.leakDischargeCoeff = ld.Cd !== undefined ? Number(ld.Cd) : 0;
    }
    if (subs.tracerInjection) {
      const td = grabKv(subs.tracerInjection);
      rec.tracerInjection = Object.keys(td)[0] || '';
    }
    details.pipes[m[1]] = rec;
  }
  // §5.281 点元油嘴 / 多相泵图回填：顶层块（块条目名 = 管名）映回管记录
  // 平铺键。§5.726 (MSCHEMA) 起点元字段只写在顶层块里（序列化不再把平铺
  // 键漏进管条目），本趟是唯一回填来源。缺键取内核 getScalarOr 同位缺省
  // （apiChoke compressibility 1 / kappa 1.3）。
  {
    const numOr = (v, d) => (v !== undefined && Number.isFinite(Number(v))
      ? Number(v) : d);
    // §5.726 (MSCHEMA): return each entry's raw body so a backfill can find a
    // nested sub-block (separators -> fluid -> blackoil) the flat grabKv pass
    // would swallow.
    const entryBodiesOf = (blockName) => {
      const out = {};
      const m = new RegExp(`^\\s*${blockName}\\s*\\{`, 'm').exec(text);
      if (!m) return out;
      let depth = 1;
      let i = m.index + m[0].length;
      while (i < text.length && depth > 0) {
        if (text[i] === '{') depth++;
        else if (text[i] === '}') depth--;
        i++;
      }
      if (depth !== 0) return out;
      const body = text.slice(m.index + m[0].length, i - 1);
      for (const em of body.matchAll(/([A-Za-z_]\w*)\s*\{/g)) {
        let d2 = 1;
        let j = em.index + em[0].length;
        while (j < body.length && d2 > 0) {
          if (body[j] === '{') d2++;
          else if (body[j] === '}') d2--;
          j++;
        }
        if (d2 !== 0) continue;
        out[em[1]] = body.slice(em.index + em[0].length, j - 1);
      }
      return out;
    };
    const entriesOf = (blockName) => {
      const out = {};
      for (const [name, body] of Object.entries(entryBodiesOf(blockName))) {
        out[name] = grabKv(body);
      }
      return out;
    };
    const backfill = (blockName, map) => {
      for (const [name, kv] of Object.entries(entriesOf(blockName))) {
        const rec = details.pipes[name];
        if (!rec) continue;
        Object.assign(rec, map(kv));
      }
    };
    // §5.726 (MSCHEMA): the four numeric point-element blocks are backfilled
    // straight from the unified schema (PIPE_DEST): destination block + key ->
    // model field. No hand-copied key table can drift from the serializer.
    const backfillSchemaBlock = (blockName) => {
      for (const [name, kv] of Object.entries(entriesOf(blockName))) {
        const rec = details.pipes[name];
        if (!rec) continue;
        for (const [field, dest] of Object.entries(PIPE_DEST)) {
          if (dest.block === blockName) rec[field] = numOr(kv[dest.key], 0);
        }
      }
    };
    backfillSchemaBlock('jetPumps');
    backfillSchemaBlock('pcpPumps');
    backfillSchemaBlock('plungerGasLifts');
    // separators carry their fluid triple inside fluid { blackoil { ... } }.
    for (const [name, body] of Object.entries(entryBodiesOf('separators'))) {
      const rec = details.pipes[name];
      if (!rec) continue;
      const inner = /blackoil\s*\{([^{}]*)\}/.exec(body);
      const flatBody = body.replace(/fluid\s*\{\s*blackoil\s*\{[^{}]*\}\s*\}/, ' ');
      const kv = grabKv(flatBody);
      const bo = inner ? grabKv(inner[1]) : {};
      for (const [field, dest] of Object.entries(PIPE_DEST)) {
        if (dest.block === 'separators') rec[field] = numOr(kv[dest.key], 0);
        else if (dest.block === 'separators.fluid.blackoil') {
          rec[field] = numOr(bo[dest.key], 0);
        }
      }
    }
    backfill('chokes', (kv) => ({
      chokePhase: WORD_TO_CHOKE_PHASE[String(kv.phase || '').trim()] ?? 0,
      chokeArea: numOr(kv.area, 0),
      chokeCd: numOr(kv.dischargeCoeff, 0),
      chokePUp: numOr(kv.upstreamPressure, 0),
      chokePDn: numOr(kv.downstreamPressure, 0),
      chokeRho: numOr(kv.rho, 0),
      chokeKappa: numOr(kv.kappa, 0),
      chokeVaporP: numOr(kv.vaporPressure, 0),
    }));
    backfill('apiChokes', (kv) => ({
      apiChokeTheory: WORD_TO_API_CHOKE_THEORY[String(kv.theory || '').trim()] ?? 0,
      apiChokeGas: WORD_TO_CHOKE_PHASE[String(kv.phase || '').trim()] ?? 0,
      apiChokeDiameter: numOr(kv.diameter, 0),
      apiChokePUp: numOr(kv.upstreamPressure, 0),
      apiChokePDn: numOr(kv.downstreamPressure, 0),
      apiChokeTUp: numOr(kv.upstreamTemperature, 0),
      apiChokeGg: numOr(kv.gasSpecificGravity, 0),
      apiChokeZ: numOr(kv.compressibility, 1),
      apiChokeKappa: numOr(kv.kappa, 1.3),
      apiChokeRho: numOr(kv.rho, 0),
      apiChokeCd: numOr(kv.dischargeCoeff, 0),
    }));
    backfill('twoPhaseChokes', (kv) => ({
      tpChokeTheory: WORD_TO_TWO_PHASE_CHOKE_THEORY[
        String(kv.theory || '').trim()] ?? 0,
      tpChokePUp: numOr(kv.upstreamPressure, 0),
      tpChokeDiameter: numOr(kv.diameter, 0),
      tpChokeGlr: numOr(kv.gasLiquidRatio, 0),
    }));
    backfill('multiphasePumpMaps', (kv) => {
      const out = {
        mpOperatingGvf: numOr(kv.operatingGvf, 0),
        mpOperatingFn: numOr(kv.operatingFn, 0),
      };
      for (const [gk, kk] of Object.entries(PUMP_MAP_LIST_KERNEL_KEYS)) {
        out[gk] = kv[kk] !== undefined ? normalizeNumList(kv[kk]) : '';
      }
      return out;
    });
  }
  // case-level tracers{}: the count + parenthesised names the kernel demands.
  const tracers = /\btracers\s*\{([^}]*)\}/.exec(text);
  if (tracers) {
    const tkv = grabKv(tracers[1]);
    details.tracers = {
      count: tkv.count !== undefined ? Number(tkv.count) : 0,
      names: tkv.names !== undefined
        ? tkv.names.replace(/[()]/g, '').split(/\s+/).filter(Boolean)
        : [],
    };
  }
  return details;
}


/**
 * Parse chflow-1d-twofluid per-frame output into an animation-ready timeline.
 * A frame starts at the "[chflow] t <t> vm <vm> dp <dp>" line and gathers the
 * per-cell lines that follow; each cell line is "cell <i> alpha <a> water <w>
 * vsl <v> vsg <g> [T <T>] [p <p>] [s <s>]" — the trailing keys depend on the
 * case's features (thermal / EOS / terrain slugs), so every pair is stored by
 * name instead of by position.
 */
export function parseTwoFluidFrames(out) {
  const frames = [];
  let cur = null;
  const tRe = /^t\s+(\S+)\s+vm\s+(\S+)\s+dp\s+(\S+)/;
  const cellRe = /^cell\s+(\d+)\s+(.*)$/;
  const nodeRe = /^node\s+(\d+)\s+p\s+(\S+)$/;
  // E7c (§5.183): face acoustic velocity "aunode <j> u <v>" — stored on the
  // frame instead of being dropped, so the slug canvas can overlay it.
  const auRe = /^aunode\s+(\d+)\s+u\s+(\S+)$/;
  for (const raw of out.split('\n')) {
    const line = raw.trim().replace('[chflow] ', '').trim();
    if (!line) continue;
    const tm = tRe.exec(line);
    if (tm) {
      if (cur) frames.push(cur);
      cur = {
        t: Number(tm[1]),
        vm: Number(tm[2]),
        dp: Number(tm[3]),
        nodeP: [],
        cells: [],
        aunode: [],
        // §5.187: the three read-only risk rows (erosion / hydrate /
        // corrosion), one per frame when the case declares riskReport{}.
        risk: { erosion: null, hydrate: null, corrosion: null },
      };
      continue;
    }
    const am = auRe.exec(line);
    if (am && cur) {
      cur.aunode[Number(am[1])] = Number(am[2]);
      continue;
    }
    // §5.187 risk rows: the tail is copied by name, the band indices stay
    // integers (the kernel's own grades).
    const erRe = /^risk erosion seg (\d+) vm (\S+) rhom (\S+) velim (\S+) ratio (\S+) over (\d+)/;
    const hyRe = /^risk hydrate seg (\d+) p (\S+) T (\S+) Teq (\S+) dTsub (\S+) grade (\d+)/;
    const coRe = /^risk corrosion co2 (\S+) h2s (\S+) band (\d+) sour (\d+)/;
    if (cur) {
      let rm = erRe.exec(line);
      if (rm) {
        cur.risk.erosion = {
          seg: Number(rm[1]), vm: Number(rm[2]), rhoM: Number(rm[3]),
          velim: Number(rm[4]), ratio: Number(rm[5]), over: Number(rm[6]),
        };
        continue;
      }
      rm = hyRe.exec(line);
      if (rm) {
        cur.risk.hydrate = {
          seg: Number(rm[1]), p: Number(rm[2]), T: Number(rm[3]), teq: Number(rm[4]),
          subcool: Number(rm[5]), grade: Number(rm[6]),
        };
        continue;
      }
      rm = coRe.exec(line);
      if (rm) {
        cur.risk.corrosion = {
          co2Partial: Number(rm[1]), h2sPartial: Number(rm[2]),
          band: Number(rm[3]), sour: Number(rm[4]) !== 0,
        };
        continue;
      }
    }
    const nm = nodeRe.exec(line);
    if (nm && cur) {
      cur.nodeP[Number(nm[1])] = Number(nm[2]);
      continue;
    }
    const cm = cellRe.exec(line);
    if (cm && cur) {
      const cell = { index: Number(cm[1]) };
      for (const stmt of cm[2].split(/\s+(?=[A-Za-z])/)) {
        const parts = stmt.trim().split(/\s+/);
        if (parts.length >= 2) {
          const num = Number(parts[1]);
          cell[parts[0]] = Number.isFinite(num) ? num : parts[1];
        }
      }
      cur.cells.push(cell);
    }
  }
  if (cur) frames.push(cur);
  return frames;
}

// ---------------------------------------------------------------------------
// Nodal analysis (U2): IPR declaration, closed-form IPR curve, VLP sampling
// ---------------------------------------------------------------------------

const NODAL_NUM_RE = '[-+]?(?:\\d+\\.?\\d*|\\.\\d+)(?:[eE][-+]?\\d+)?';

/** Body + inner span of a top-level `name { ... }` block; null if absent. */
function nodalBlockBody(text, name) {
  const re = new RegExp(`\\b${name}\\s*\\{`);
  const m = re.exec(text);
  if (!m) return null;
  const open = m.index + m[0].length - 1;
  let depth = 0;
  for (let i = open; i < text.length; i += 1) {
    if (text[i] === '{') depth += 1;
    else if (text[i] === '}') {
      depth -= 1;
      if (depth === 0) return { body: text.slice(open + 1, i), start: open + 1, end: i, kwStart: m.index };
    }
  }
  return null;
}

function nodalNum(body, key) {
  const m = new RegExp(`\\b${key}\\s+(${NODAL_NUM_RE})`).exec(body);
  return m ? Number(m[1]) : NaN;
}

/**
 * Parse the ipr{} declaration of a nodal case dictionary into the closed-form
 * spec the kernel's Nodal.h uses (mirrored here only for drawing the curve;
 * all physics stays in the engine). Throws without an ipr{} block.
 */
export function parseNodalIpr(text) {
  const blk = nodalBlockBody(text, 'ipr');
  if (!blk) throw new Error('nodal 字典缺少 ipr{} 块');
  const form = (/\bform\s+(\w+)/.exec(blk.body) || [])[1] || 'linear';
  const pRes = nodalNum(blk.body, 'reservoirPressure');
  if (!Number.isFinite(pRes) || pRes <= 0) throw new Error('ipr{} 缺少有效 reservoirPressure');
  const spec = { form, pRes };
  if (form === 'linear') {
    spec.J = nodalNum(blk.body, 'productivityIndex');
    if (!Number.isFinite(spec.J) || spec.J <= 0) throw new Error('linear ipr 缺少 productivityIndex');
    spec.qAof = pRes * spec.J;
  } else if (form === 'vogel') {
    spec.qmax = nodalNum(blk.body, 'maxRate');
    if (!Number.isFinite(spec.qmax) || spec.qmax <= 0) throw new Error('vogel ipr 缺少 maxRate');
    spec.qAof = spec.qmax;
  } else if (form === 'jones') {
    spec.C = nodalNum(blk.body, 'deliverability');
    spec.n = nodalNum(blk.body, 'exponent');
    if (!Number.isFinite(spec.C) || !Number.isFinite(spec.n) || spec.n <= 0) {
      throw new Error('jones ipr 缺少 deliverability/exponent');
    }
    spec.qAof = spec.C * pRes ** (2 * spec.n);
  } else if (form === 'jones3') {
    // Jones 1976 three-term: q = C dP (1 + A sqrt(dP) + B dP)
    spec.C = nodalNum(blk.body, 'deliverability');
    spec.A = nodalNum(blk.body, 'jonesA') || 0;
    spec.B = nodalNum(blk.body, 'jonesB') || 0;
    if (!Number.isFinite(spec.C) || spec.C <= 0 || spec.A < 0 || spec.B < 0) {
      throw new Error('jones3 ipr 缺少 deliverability 或 jonesA/jonesB 为负');
    }
    spec.qAof = spec.C * pRes * (1 + spec.A * Math.sqrt(pRes) + spec.B * pRes);
  } else if (form === 'transient') {
    // infinite-acting transient radial flow PI (mirrors IpR::transientPI)
    const k = nodalNum(blk.body, 'permeability');
    const phi = nodalNum(blk.body, 'porosity');
    const h = nodalNum(blk.body, 'thickness');
    const mu = nodalNum(blk.body, 'viscosity');
    const ct = nodalNum(blk.body, 'compressibility');
    const rw = nodalNum(blk.body, 'wellboreRadius');
    const t = nodalNum(blk.body, 'time');
    const s0 = nodalNum(blk.body, 'skin') || 0;
    const b = nodalNum(blk.body, 'formationVolumeFactor') || 1;
    const dd = nodalNum(blk.body, 'damageDiameter') || 0;
    const kd = nodalNum(blk.body, 'damagePermeability') || 0;
    if ([k, phi, h, mu, ct, rw, t, b].some((x) => !Number.isFinite(x) || x <= 0)) {
      throw new Error('transient ipr 缺少渗透率/孔隙度/厚度/粘度/压缩系数/井半径/时间');
    }
    let s = s0;
    if (dd > 0 && kd > 0) s += (k / kd - 1) * Math.log(dd / (2 * rw));
    const tD = (k * t) / (phi * mu * ct * rw * rw);
    const bracket = Math.log(tD) + 0.80907 + 2 * s;
    if (!(bracket > 0)) throw new Error('transient ipr: ln(t_D)+0.80907+2s 必须为正');
    spec.J = (4 * Math.PI * k * h) / (mu * b * bracket);
    spec.qAof = spec.J * pRes;
  } else {
    throw new Error(`未知 ipr form: ${form}`);
  }
  spec.jRef = spec.qAof / pRes;
  return spec;
}

/**
 * Closed-form IPR curve p(q) for the parsed spec (the same forms as Nodal.h:
 * linear/transient p = pRes - q/J; Vogel q/qmax = 1 - 0.2x - 0.8x^2 with
 * x = p/pRes; jones q = C (pRes^2 - p^2)^n; jones3 q = C dP (1 + A sqrt(dP)
 * + B dP)). n+1 points, q ascending.
 */
export function iprCurvePoints(spec, n = 48) {
  const pts = [];
  const { pRes, form } = spec;
  if (form === 'linear' || form === 'transient') {
    for (let i = 0; i <= n; i += 1) {
      const q = (spec.qAof * i) / n;
      pts.push({ q, p: pRes - q / spec.J });
    }
  } else if (form === 'vogel') {
    for (let i = 0; i <= n; i += 1) {
      const x = 1 - i / n; // p/pRes descending -> q ascending
      const p = x * pRes;
      pts.push({ q: spec.qmax * (1 - 0.2 * x - 0.8 * x * x), p });
    }
  } else if (form === 'jones3') {
    for (let i = 0; i <= n; i += 1) {
      const p = (1 - i / n) * pRes;
      const dp = pRes - p;
      pts.push({ q: spec.C * dp * (1 + spec.A * Math.sqrt(dp) + spec.B * dp), p });
    }
  } else { // jones
    for (let i = 0; i <= n; i += 1) {
      const x = 1 - i / n;
      const p = x * pRes;
      pts.push({ q: spec.C * (pRes ** 2 - p * p) ** spec.n, p });
    }
  }
  return pts;
}

// ---------------------------------------------------------------------------
// Template side-by-side comparison (U13)
// ---------------------------------------------------------------------------

function mergeRunRows(la, lb, field) {
  const map = new Map();
  for (const it of la || []) map.set(it.name, { name: it.name, a: it[field], b: NaN });
  for (const it of lb || []) {
    const e = map.get(it.name);
    if (e) e.b = it[field];
    else map.set(it.name, { name: it.name, a: NaN, b: it[field] });
  }
  return [...map.values()].map((r) => ({ ...r, d: r.a - r.b }));
}

/**
 * Align two steady SolverSummary batches (template vs current model) by
 * entity name: rows carry a = template value, b = current value, d = a - b.
 * Names present in only one run keep NaN on the other side (shown as —).
 */
export function compareSteadyRuns(template, current) {
  return {
    nodes: mergeRunRows(template?.nodes, current?.nodes, 'pressure'),
    pipes: mergeRunRows(template?.pipes, current?.pipes, 'q'),
  };
}

// ---------------------------------------------------------------------------
// PVT fluid wizard (U4): flash case serialization + chflow-pvt report parser
// ---------------------------------------------------------------------------

/** Component names the PR feed accepts (ComponentData built-in table). */
export const PVT_COMPONENTS = [
  'methane', 'ethane', 'propane', 'nButane', 'nPentane', 'nHexane',
  'nHeptane', 'nOctane', 'nNonane', 'nDecane', 'CO2', 'N2', 'H2S',
];

/**
 * Serialize the wizard's spec into a `chflow-pvt` flash dictionary. The
 * composition is declared as-is (the kernel normalizes); viscosity /
 * surfaceTension blocks are gated exactly as the app reads them.
 */
export function pvtFlashCaseText(spec) {
  const comps = (spec.components || []).filter(
    (c) => c.name && Number.isFinite(c.z) && c.z > 0,
  );
  if (!comps.length) throw new Error('PVT：至少需要一个组分（名称 + 摩尔分数 > 0）');
  const ps = (spec.pressures || []).filter(Number.isFinite);
  if (!ps.length) throw new Error('PVT：需要压力网格');
  const T = Number(spec.temperature);
  if (!Number.isFinite(T) || T <= 0) throw new Error('PVT：需要有效温度 (K)');
  const lines = [
    `temperature ${T};`,
    '',
    `pressures (${ps.join(' ')});`,
    '',
    'composition',
    '{',
    ...comps.map((c) => `    ${c.name} ${c.z};`),
    '}',
    '',
    'solve',
    '{',
    '    tol 1.0e-12;',
    '    maxIter 500;',
    `    bubblePoint ${spec.bubble ? 'yes' : 'no'};`,
    '}',
  ];
  if (spec.viscosity) lines.push('', 'viscosity', '{', '    model lbc;', '}');
  if (spec.surfaceTension) {
    lines.push('', 'surfaceTension', '{', '    model weinaugKatz;',
      '    parachors fromTable;', '}');
  }
  return `${lines.join('\n')}\n`;
}

/**
 * Parse the full `chflow-pvt` text report into per-(T,p) flash rows plus the
 * bubble point and any tabulated property. Numbers stay SI; the GUI converts
 * at display time. Throws on output without a single flash row.
 */
export function parsePvtOutput(out) {
  const res = {
    nComponents: 0,
    components: [],
    molarMass: NaN,
    flashes: [],
    bubble: null,
    tables: [],
  };
  let cur = null;
  let m;
  for (const raw of out.split('\n')) {
    const line = raw.trim().replace('[chflow] ', '').trim();
    if ((m = /^pvt:\s+(\d+)\s+components,\s+feed\s+(.*?)\s+molarMass\s+(\S+)$/.exec(line))) {
      res.nComponents = Number(m[1]);
      res.components = m[2].trim().split(/\s+/).map((t) => {
        const [name, z] = t.split('=');
        return { name, z: Number(z) };
      });
      res.molarMass = Number(m[3]);
    } else if ((m = /^pvt flash T (\S+) p (\S+) beta (\S+) single (\S+) iterations (\S+) converged (\S+) residual (\S+)$/.exec(line))) {
      cur = {
        T: Number(m[1]), p: Number(m[2]), beta: Number(m[3]),
        single: m[4] === '1', iterations: Number(m[5]),
        converged: m[6] === '1', residual: Number(m[7]),
        x: {}, y: {},
      };
      res.flashes.push(cur);
    } else if (cur && (m = /^pvt liquid rho (\S+) M (\S+)$/.exec(line))) {
      cur.rhoL = Number(m[1]);
      cur.ML = Number(m[2]);
    } else if (cur && (m = /^pvt vapour rho (\S+) M (\S+)$/.exec(line))) {
      cur.rhoV = Number(m[1]);
      cur.MV = Number(m[2]);
    } else if (cur && (m = /^pvt (x|y) (\S+) (\S+)$/.exec(line))) {
      cur[m[1]][m[2]] = Number(m[3]);
    } else if (cur && (m = /^pvt viscosity liquid (\S+) vapour (\S+)$/.exec(line))) {
      cur.muL = Number(m[1]);
      cur.muV = Number(m[2]);
    } else if (cur && (m = /^pvt surfaceTension (\S+)$/.exec(line))) {
      cur.sigma = Number(m[1]);
    } else if ((m = /^pvt bubble T (\S+) p (\S+)$/.exec(line))) {
      res.bubble = { T: Number(m[1]), p: Number(m[2]) };
    } else if ((m = /^pvt table (\S+) T (\S+) p (\S+) value (\S+)$/.exec(line))) {
      res.tables.push({ prop: m[1], T: Number(m[2]), p: Number(m[3]), value: Number(m[4]) });
    }
  }
  if (!res.flashes.length) throw new Error('非 chflow-pvt 输出（无 pvt flash 行）');
  return res;
}

/**
 * Read an existing flash dictionary back into the wizard spec (template ->
 * 向导回填). Composition entries are `name z;` pairs inside composition{}.
 */
export function parsePvtCaseDict(text) {
  const tm = new RegExp(`\\btemperature\\s+(${NODAL_NUM_RE})`).exec(text);
  const pm = /pressures\s*\(([^)]*)\)/.exec(text);
  const comp = nodalBlockBody(text, 'composition');
  const components = [];
  if (comp) {
    const re = new RegExp(`([A-Za-z_]\\w*)\\s+(${NODAL_NUM_RE})\\s*;`, 'g');
    let m;
    while ((m = re.exec(comp.body)) !== null) components.push({ name: m[1], z: Number(m[2]) });
  }
  return {
    temperature: tm ? Number(tm[1]) : NaN,
    pressures: pm ? pm[1].trim().split(/[\s,]+/).map(Number).filter(Number.isFinite) : [],
    components,
    bubble: /bubblePoint\s+yes/.test(text),
    viscosity: /\bviscosity\s*\{/.test(text),
    surfaceTension: /\bsurfaceTension\s*\{/.test(text),
  };
}

/**
 * Group parsed flashes by temperature for the rho/mu/sigma-vs-p charts:
 * one entry per T, ascending, each carrying the pressure-ascending rows.
 */
export function pvtCurvesByT(parsed) {
  const byT = new Map();
  for (const f of parsed.flashes) {
    if (!byT.has(f.T)) byT.set(f.T, []);
    byT.get(f.T).push(f);
  }
  return [...byT.entries()]
    .sort((a, b) => a[0] - b[0])
    .map(([T, rows]) => ({ T, rows: rows.sort((x, y) => x.p - y.p) }));
}

// ---------------------------------------------------------------------------
// Scenario manager (U1): batch-run row normalization for both engines
// ---------------------------------------------------------------------------

/**
 * Normalize a `run_transient_texts` batch: per-scenario convergence, frame
 * count, end-of-run p/Q and peak p for the first declared node/pipe, plus the
 * raw series for the overlay chart. Failed rows keep their error, no fake 0s.
 */
export function scenarioRowsTransient(batch) {
  return (batch || []).map((r) => {
    if (!r || !r.ok) return { ok: false, error: String((r && r.error) || '未知错误'), series: null };
    const s = r.series;
    const samples = s.samples || [];
    const last = samples[samples.length - 1] || {};
    const n0 = s.node_names[0];
    const p0 = s.pipe_names[0];
    return {
      ok: true,
      steps: s.steps,
      tEnd: last.t ?? NaN,
      pEnd: n0 !== undefined ? last.pressure?.[n0] : NaN,
      qEnd: p0 !== undefined ? last.flow?.[p0] : NaN,
      pPeak: n0 !== undefined
        ? Math.max(...samples.map((x) => x.pressure?.[n0] ?? -Infinity))
        : NaN,
      series: s,
    };
  });
}

/** Normalize a `run_case_texts` batch for the scenario table. */
export function scenarioRowsSteady(batch) {
  return (batch || []).map((r) => {
    if (!r || !r.ok) return { ok: false, error: String((r && r.error) || '未知错误') };
    const sum = r.summary || {};
    const pipes = sum.pipes || [];
    return {
      ok: true,
      converged: !!sum.converged,
      iterations: sum.iterations || 0,
      residual: sum.residual ?? NaN,
      qEnd: pipes.length ? pipes[pipes.length - 1].q : NaN,
      maxDp: pipes.length ? Math.max(...pipes.map((p) => Math.abs(p.dp || 0))) : NaN,
      summary: sum,
    };
  });
}

// ---------------------------------------------------------------------------
// Monitor variable tree (U5): layered checkbox selection over declared series
// ---------------------------------------------------------------------------

/**
 * Build the 节点 / 管段 / 瞬态帧 checkbox tree from a transient result. Only
 * quantities the kernel actually declared per frame appear (hydrate vanishes
 * without the hydrate model, alpha without a regime), so the tree is the
 * sample's own key set - never a fixed guess list.
 */
export function buildMonitorTree(t) {
  const s0 = t.samples[0] || {};
  const has = (obj, name) => Number.isFinite((s0[obj] || {})[name]);
  const groups = [];
  const nodeItems = t.nodeNames
    .map((n) => {
      const hydrate = has('hydrate', n);
      return {
        label: n,
        // E10: name the hydrate model by engine source; one note per node item
        // covers all of this node's series (only the hydrate series is annotated
        // by the UI via hydrateSeriesNote).
        note: hydrate ? hydrateSeriesNote(`hydrate:${n}`) : null,
        series: [
          ...(has('pressure', n) ? [`p:${n}`] : []),
          ...(has('alpha', n) ? [`alpha:${n}`] : []),
          ...(hydrate ? [`hydrate:${n}`] : []),
        ],
      };
    })
    .filter((it) => it.series.length);
  if (nodeItems.length) groups.push({ id: 'nodes', label: '节点', items: nodeItems });
  const pipeItems = t.pipeNames
    .map((n) => ({ label: n, series: has('flow', n) ? [`Q:${n}`] : [] }))
    .filter((it) => it.series.length);
  if (pipeItems.length) groups.push({ id: 'pipes', label: '管段', items: pipeItems });
  // increment 5c-2 (ctrlout): the OLGA Controller group's output surface, one
  // item per controller, series ids `ctrl:<name>:<VAR>` mirroring the
  // variable names of output_variables.json (group=Controller).
  const ctrlItems = (t.ctrlNames || [])
    .map((n) => ({
      label: n,
      series: Object.keys((s0.ctrl || {})[n] || {})
        .map((v) => `ctrl:${n}:${v}`),
    }))
    .filter((it) => it.series.length);
  if (ctrlItems.length) groups.push({ id: 'ctrls', label: '控制器', items: ctrlItems });
  // increment 5c-3 (pigout): the OLGA Pig group's output surface, one item
  // per declared pig, series ids `pig:<pipe>:<VAR>` mirroring the variable
  // names of output_variables.json (group=Pig).
  const pigItems = (t.pigNames || [])
    .map((n) => ({
      label: n,
      series: Object.keys((s0.pig || {})[n] || {})
        .map((v) => `pig:${n}:${v}`),
    }))
    .filter((it) => it.series.length);
  if (pigItems.length) groups.push({ id: 'pigs', label: '清管器', items: pigItems });
  // increment 5c-4 (tracerout): the OLGA Tracer age group's output surface,
  // one item per pipe-species, series ids `tracer:<pipe>:<slot>:<VAR>`
  // mirroring the variable names of output_variables.json (group=Tracer age).
  const tracerItems = (t.tracerKeys || [])
    .map((k) => ({
      label: (t.tracerSpecies && t.tracerSpecies[k]) || k,
      series: Object.keys((s0.tracer || {})[k] || {})
        .map((v) => `tracer:${k}:${v}`),
    }))
    .filter((it) => it.series.length);
  if (tracerItems.length) groups.push({ id: 'tracers', label: '示踪剂', items: tracerItems });
  // increment 5c-5 (valveout): the OLGA Valve group's output surface, one item
  // per valved pipe, series ids `valve:<pipe>:<VAR>` mirroring the variable
  // names of output_variables.json (group=Valve); KV is the kernel's own
  // position reading (effective K(t)).
  const valveItems = (t.valveNames || [])
    .map((n) => ({
      label: n,
      series: Object.keys((s0.valve || {})[n] || {})
        .map((v) => `valve:${n}:${v}`),
    }))
    .filter((it) => it.series.length);
  if (valveItems.length) groups.push({ id: 'valves', label: '阀门', items: valveItems });
  // increment 5c-6 (leakout): the OLGA Leak group's output surface, one item
  // per leaking pipe, series ids `leak:<pipe>:<VAR>` mirroring the variable
  // names of output_variables.json (group=Leak).
  const leakItems = (t.leakNames || [])
    .map((n) => ({
      label: n,
      series: Object.keys((s0.leak || {})[n] || {})
        .map((v) => `leak:${n}:${v}`),
    }))
    .filter((it) => it.series.length);
  if (leakItems.length) groups.push({ id: 'leaks', label: '泄漏', items: leakItems });
  // increment 5c-7 (pumpout): the OLGA Pump group's output surface, one item
  // per ESP-carrying pipe, series ids `pump:<pipe>:<VAR>` mirroring the
  // variable names of output_variables.json (group=Pump).
  const pumpItems = (t.pumpNames || [])
    .map((n) => ({
      label: n,
      series: Object.keys((s0.pump || {})[n] || {})
        .map((v) => `pump:${n}:${v}`),
    }))
    .filter((it) => it.series.length);
  if (pumpItems.length) groups.push({ id: 'pumps', label: '泵', items: pumpItems });
  // increment 5c-8 (wellout): the OLGA Well group's output surface, one item
  // per declared reservoir, series ids `well:<名>:<VAR>` mirroring the
  // variable names of output_variables.json (group=Well).
  const wellItems = (t.wellNames || [])
    .map((n) => ({
      label: n,
      series: Object.keys((s0.well || {})[n] || {})
        .map((v) => `well:${n}:${v}`),
    }))
    .filter((it) => it.series.length);
  if (wellItems.length) groups.push({ id: 'wells', label: '井', items: wellItems });
  // increment 5c-9 (nodeout): the OLGA Node group's output surface, one item
  // per declared reservoir (the kernel's boundary influx node), series ids
  // `bou:<名>:<VAR>` mirroring the variable names of
  // output_variables.json (group=Node).
  const nodeOutItems = (t.nodeOutNames || [])
    .map((n) => ({
      label: n,
      series: Object.keys((s0.nodeOut || {})[n] || {})
        .map((v) => `bou:${n}:${v}`),
    }))
    .filter((it) => it.series.length);
  if (nodeOutItems.length) groups.push({ id: 'boundary', label: '边界节点', items: nodeOutItems });
  // increment 5c-10 (branchout): the OLGA Branch group's output surface, one
  // item per pipe, series ids `br:<管>:<VAR>` mirroring the variable names
  // of output_variables.json (group=Branch).
  const branchItems = (t.branchNames || [])
    .map((n) => ({
      label: n,
      series: Object.keys((s0.branch || {})[n] || {})
        .map((v) => `br:${n}:${v}`),
    }))
    .filter((it) => it.series.length);
  if (branchItems.length) groups.push({ id: 'branches', label: '管段', items: branchItems });
  // increment 5c-11 (volumeout): the OLGA Volume group's output surface, one
  // item per node, series ids `vol:<节点>:<VAR>` mirroring the variable
  // names of output_variables.json (group=Volume).
  const volItems = (t.volNames || [])
    .map((n) => ({
      label: n,
      series: Object.keys((s0.vol || {})[n] || {})
        .map((v) => `vol:${n}:${v}`),
    }))
    .filter((it) => it.series.length);
  if (volItems.length) groups.push({ id: 'volumes', label: '体积', items: volItems });
  // increment 5c-12 (sourceout): the OLGA Source group's output surface, one
  // item per declared source, series ids `src:<源>:<VAR>` mirroring the
  // variable names of output_variables.json (group=Source).
  const srcItems = (t.srcNames || [])
    .map((n) => ({
      label: n,
      series: Object.keys((s0.src || {})[n] || {})
        .filter((v) => v !== 'NODE')
        .map((v) => `src:${n}:${v}`),
    }))
    .filter((it) => it.series.length);
  if (srcItems.length) groups.push({ id: 'sources', label: '源/汇', items: srcItems });
  // 5.475 (G1): the OLGA Jet pump group's output surface, one item per jet
  // pump, series ids `jet:<名>:<VAR>` mirroring the group's variable names
  // plus the kernel card's own flowRatio/headRatio/efficiency.
  const jetItems = (t.jetNames || [])
    .map((n) => ({
      label: n,
      series: Object.keys((s0.jet || {})[n] || {})
        .map((v) => `jet:${n}:${v}`),
    }))
    .filter((it) => it.series.length);
  if (jetItems.length) groups.push({ id: 'jets', label: '喷射泵', items: jetItems });
  // 5.475 (G2): the OLGA Global group's honest subset, series ids
  // `global:<VAR>` for the one per-frame global line.
  const globalVars = Object.keys((s0.global) || {});
  if (globalVars.length) {
    groups.push({
      id: 'global',
      label: '全局',
      items: [{ label: '全局指标', series: globalVars.map((v) => `global:${v}`) }],
    });
  }
  const frameItems = [];
  if (s0.pressure && Object.keys(s0.pressure).length) {
    frameItems.push({ label: '压力包络 min/max', series: ['env:p'] });
  }
  if (s0.alpha && Object.keys(s0.alpha).length) {
    frameItems.push({ label: '全节点平均持液率', series: ['avg:alpha'] });
  }
  frameItems.push({ label: '帧游标（当前帧标记）', series: ['marker'] });
  groups.push({ id: 'frames', label: '瞬态帧', items: frameItems });
  return groups;
}

/** Per-sample values for one tree series id; null for unknown ids. */
export function monitorSeriesValues(samples, series) {
  const [kind, ...rest] = series.split(':');
  const name = rest.join(':');
  if (kind === 'ctrl') {
    const [ctrlName, varName] = rest;
    return samples.map((s) => s.ctrl?.[ctrlName]?.[varName]);
  }
  if (kind === 'pig') {
    const [pigName, varName] = rest;
    return samples.map((s) => s.pig?.[pigName]?.[varName]);
  }
  if (kind === 'tracer') {
    const [pipeName, slot, varName] = rest;
    const key = `${pipeName}:${slot}`;
    return samples.map((s) => s.tracer?.[key]?.[varName]);
  }
  if (kind === 'valve') {
    const [pipeName, varName] = rest;
    return samples.map((s) => s.valve?.[pipeName]?.[varName]);
  }
  if (kind === 'leak') {
    const [pipeName, varName] = rest;
    return samples.map((s) => s.leak?.[pipeName]?.[varName]);
  }
  if (kind === 'pump') {
    const [pipeName, varName] = rest;
    return samples.map((s) => s.pump?.[pipeName]?.[varName]);
  }
  if (kind === 'well') {
    const [wellName, varName] = rest;
    return samples.map((s) => s.well?.[wellName]?.[varName]);
  }
  if (kind === 'bou') {
    const [bouName, varName] = rest;
    return samples.map((s) => s.nodeOut?.[bouName]?.[varName]);
  }
  if (kind === 'br') {
    const [pipeName, varName] = rest;
    return samples.map((s) => s.branch?.[pipeName]?.[varName]);
  }
  if (kind === 'vol') {
    const [nodeName, varName] = rest;
    return samples.map((s) => s.vol?.[nodeName]?.[varName]);
  }
  if (kind === 'src') {
    const [srcName, varName] = rest;
    return samples.map((s) => s.src?.[srcName]?.[varName]);
  }
  if (kind === 'jet') {
    const [jetName, varName] = rest;
    return samples.map((s) => s.jet?.[jetName]?.[varName]);
  }
  if (kind === 'global') {
    return samples.map((s) => s.global?.[name]);
  }
  if (kind === 'p') return samples.map((s) => s.pressure?.[name]);
  if (kind === 'alpha') return samples.map((s) => s.alpha?.[name]);
  if (kind === 'hydrate') return samples.map((s) => s.hydrate?.[name]);
  if (kind === 'Q') return samples.map((s) => s.flow?.[name]);
  if (kind === 'avg' && name === 'alpha') {
    return samples.map((s) => {
      const vals = Object.values(s.alpha || {}).filter(Number.isFinite);
      return vals.length ? vals.reduce((a, b) => a + b, 0) / vals.length : NaN;
    });
  }
  return null;
}

/** Frame-wide min/max envelope of a declared quantity (瞬态帧 band). */
export function monitorEnvBand(samples, qty) {
  const key = qty === 'p' ? 'pressure' : qty;
  return samples.map((s) => {
    const vals = Object.values(s[key] || {}).filter(Number.isFinite);
    if (!vals.length) return { lo: NaN, hi: NaN };
    return { lo: Math.min(...vals), hi: Math.max(...vals) };
  });
}

// ---------------------------------------------------------------------------
// Slug timeline (U3): multi-quantity overlay series + flow-assurance bands
// ---------------------------------------------------------------------------

/** Cell keys the two-fluid frame carries numerically (order of first sight,
 *  `index` excluded); drives the slug tab's series checkboxes. */
export function slugSeriesKeys(frames) {
  const seen = new Set();
  const keys = [];
  for (const fr of frames) {
    for (const c of fr.cells) {
      for (const [k, v] of Object.entries(c)) {
        if (k === 'index' || seen.has(k)) continue;
        if (typeof v === 'number' && Number.isFinite(v)) {
          seen.add(k);
          keys.push(k);
        }
      }
    }
  }
  // the terrain-slug output carries pressure on `node` lines instead of cells
  if (!seen.has('p') && frames.some((fr) => (fr.nodeP || []).some(Number.isFinite))) {
    keys.push('p');
  }
  return keys;
}

/** Band definitions over the kernel's own per-cell flags: a cell belongs to
 *  the band when its declared value is > 0 (s = slug slip marker, h = hydrate,
 *  wax = wax deposition, sand = sand/bed load, inh = inhibitor present).
 *
 *  E10 label caveat: the `h` here is the two-fluid cell hydrate fraction from
 *  the ln(p) equilibrium line (§5.127/§5.141), NOT the 1D transient constant-
 *  rate `dh/dt=k(1-h)` fraction shown in the monitor tree. The label says so. */
export const SLUG_BAND_DEFS = [
  { key: 's', label: '段塞', color: '#ff6b6b' },
  { key: 'h', label: '水合物 h(ln p 平衡)', color: '#7db86a' },
  { key: 'wax', label: '蜡', color: '#c9a06a' },
  { key: 'sand', label: '砂', color: '#d9c26a' },
  { key: 'inh', label: '抑制剂', color: '#4bb3c4' },
];

/**
 * E10 (§4.2): GUI output must name the hydrate model by its engine source.
 * There are four in-tree semantics for a quantity called "hydrate":
 *   - 1D transient `hydrate` fraction: constant-rate dh/dt=k(1-h), no equilibrium;
 *   - two-fluid cell `h`: ln(p) equilibrium line + kinetics (Teq/dTsub optional);
 *   - pvt Clausius-Clapeyron equilibrium curve;
 *   - pvt declarative vdW-Platteeuw PWHc state packet (§5.171).
 * This helper returns a short annotation for a monitor series id so the tree
 * and curve legend can show which one a plotted `hydrate:*` series belongs to.
 * Non-hydrate series return null (no annotation needed).
 */
export function hydrateSeriesNote(seriesId) {
  if (typeof seriesId !== 'string' || !seriesId.startsWith('hydrate:')) return null;
  return '1D 瞬态常速率 h=dh/dt=k(1−h)，非平衡线';
}

/** Contiguous [from, to] cell-index runs per band key for one frame; only
 *  keys the frame actually carries produce entries. */
export function slugBands(frame) {
  const out = [];
  for (const def of SLUG_BAND_DEFS) {
    const has = frame.cells.some((c) => Number.isFinite(c[def.key]) && c[def.key] > 0);
    if (!has) continue;
    const runs = [];
    let run = null;
    frame.cells.forEach((c, i) => {
      const on = Number.isFinite(c[def.key]) && c[def.key] > 0;
      if (on && !run) run = { from: i, to: i };
      else if (on) run.to = i;
      else if (run) {
        runs.push(run);
        run = null;
      }
    });
    if (run) runs.push(run);
    out.push({ ...def, runs });
  }
  return out;
}

/**
 * Productivity indices for VLP sampling: a geometric grid around the declared
 * IPR's equivalent J (qAof/pRes), spanning five decades. Running the nodal
 * solver once per J (with the ipr replaced by that linear form) yields working
 * points that all lie on the wellbore's VLP curve at the fixed wellhead.
 */
export function vlpSampleJs(spec, count = 13) {
  const js = [];
  for (let k = 0; k < count; k += 1) {
    js.push(spec.jRef * 10 ** (-3 + (6 * k) / (count - 1)));
  }
  return js;
}

// ---------------------------------------------------------------------------
// U6 (§5.152): post-processing derived fields — Green-Gauss velocity gradient
// (vorticity |ω| and Q criterion) and cell-threshold isosurface patches. Both
// read only the kernel's own VTU geometry (points / cells / face rings); no
// physics is recomputed, these are CFD-Post-style derived quantities.
// ---------------------------------------------------------------------------

/**
 * Shared-face adjacency from the VTU face rings: key a face by its sorted
 * vertex ids, pair the (cell, ringIndex) occurrences. Returns
 * `{ pairs: [{a, ia, b, ib}], nbrs }` where `nbrs[c][i]` is the cell sharing
 * face i of cell c, or -1 for boundary faces. Null when faces are absent.
 */
export function faceAdjacency(cells, cellFaces) {
  if (!cellFaces || cellFaces.length !== cells.length) return null;
  const byId = new Map();
  const nbrs = cells.map((_, c) => cellFaces[c].map(() => -1));
  const pairs = [];
  cellFaces.forEach((rings, c) => {
    rings.forEach((ring, i) => {
      if (ring.length < 3) return;
      const key = [...ring].sort((x, y) => x - y).join(',');
      const seen = byId.get(key);
      if (seen === undefined) {
        byId.set(key, { c, i });
      } else {
        nbrs[seen.c][seen.i] = c;
        nbrs[c][i] = seen.c;
        pairs.push({ a: seen.c, ia: seen.i, b: c, ib: i });
        byId.delete(key);
      }
    });
  });
  return { pairs, nbrs };
}

/**
 * Green-Gauss gradient of a cell-centred vector field: G_c[i][j] = dU_j/dx_i
 * = (1/V_c) Σ_f A_f ⊗ U_f, with the face value U_f averaged over the two
 * adjacent cells (own value on boundary faces). Face area vectors are
 * re-oriented outward from each cell by the centroid test, so the writer's
 * ring order never matters. Exact for linear fields on symmetric stencils.
 */
export function greenGaussVelocityGradient(points, cells, cellFaces, cellU) {
  const volumes = cellVolumes(points, cells, cellFaces);
  const adj = faceAdjacency(cells, cellFaces);
  if (!volumes || !adj) return null;
  return cells.map((vids, c) => {
    const centre = cellCentroid(points, vids);
    const g = [0, 0, 0, 0, 0, 0, 0, 0, 0]; // row-major dU_j/dx_i
    cellFaces[c].forEach((ring, i) => {
      if (ring.length < 3) return;
      const s = areaVector(points, ring);
      const f = cellCentroid(points, ring);
      let ax = s.x, ay = s.y, az = s.z;
      if (ax * (f.x - centre.x) + ay * (f.y - centre.y) + az * (f.z - centre.z) < 0) {
        ax = -ax; ay = -ay; az = -az; // force outward orientation
      }
      const n = adj.nbrs[c][i];
      const own = cellU[c] || [0, 0, 0];
      const nb = n >= 0 ? (cellU[n] || [0, 0, 0]) : own;
      const uf = [(own[0] + nb[0]) / 2, (own[1] + nb[1]) / 2, (own[2] + nb[2]) / 2];
      const a = [ax, ay, az];
      for (let p = 0; p < 3; p += 1)
        for (let q = 0; q < 3; q += 1)
          g[3 * p + q] += a[p] * uf[q];
    });
    const v = volumes[c] || 1;
    return g.map((x) => x / v);
  });
}

/**
 * Vorticity magnitude and Q criterion per cell from the Green-Gauss tensor.
 * ω = curl U (g[i][j] = dU_j/dx_i), Q = (|Ω|² − |S|²)/2 with S/Ω the
 * symmetric / antisymmetric parts. Returns null when the VTU carries no
 * faces array (nothing to integrate over).
 */
export function vorticityAndQ(points, cells, cellFaces, cellU) {
  const grads = greenGaussVelocityGradient(points, cells, cellFaces, cellU);
  if (!grads) return null;
  const omega = [];
  const mag = [];
  const q = [];
  for (const g of grads) {
    const wx = g[3 * 1 + 2] - g[3 * 2 + 1];
    const wy = g[3 * 2 + 0] - g[3 * 0 + 2];
    const wz = g[3 * 0 + 1] - g[3 * 1 + 0];
    omega.push([wx, wy, wz]);
    mag.push(Math.hypot(wx, wy, wz));
    let om2 = 0;
    let s2 = 0;
    for (let i = 0; i < 3; i += 1) {
      for (let j = 0; j < 3; j += 1) {
        const antisym = (g[3 * i + j] - g[3 * j + i]) / 2;
        const sym = (g[3 * i + j] + g[3 * j + i]) / 2;
        om2 += antisym * antisym;
        s2 += sym * sym;
      }
    }
    q.push((om2 - s2) / 2);
  }
  return { omega, mag, q };
}

/**
 * Isosurface patches of a cell-centred scalar at `threshold`: every internal
 * face whose two adjacent values straddle the level becomes a quad taken from
 * the face ring, shifted along the cell-centre line to the linear crossing
 * fraction f = (t − a)/(b − a). Returns { patches: [ring-of-xyz], f: [..],
 * src: [[a, b], ..] } (src lets the view drop patches killed by clipping).
 */
export function isoSurfacePatches(points, cells, cellFaces, values, threshold) {
  const adj = faceAdjacency(cells, cellFaces);
  const out = { patches: [], f: [], src: [] };
  if (!adj) return out;
  for (const { a, ia, b } of adj.pairs) {
    const va = values[a];
    const vb = values[b];
    if (!Number.isFinite(va) || !Number.isFinite(vb)) continue;
    if ((va - threshold) * (vb - threshold) >= 0) continue;
    if (Math.abs(vb - va) < 1e-300) continue;
    const f = (threshold - va) / (vb - va);
    const ca = cellCentroid(points, cells[a]);
    const cb = cellCentroid(points, cells[b]);
    const dx = (f - 0.5) * (cb.x - ca.x);
    const dy = (f - 0.5) * (cb.y - ca.y);
    const dz = (f - 0.5) * (cb.z - ca.z);
    out.patches.push(cellFaces[a][ia].map((v) => [
      points[v].x + dx, points[v].y + dy, points[v].z + dz,
    ]));
    out.f.push(f);
    out.src.push([a, b]);
  }
  return out;
}

// ---------------------------------------------------------------------------
// U9 (§5.153): CFD-Post-style export — every-cell field CSV and a planar
// profile CSV. Both read only the kernel's VTU payload; the plane selection
// mirrors evaluateReports' face-centre projection rule exactly.
// ---------------------------------------------------------------------------

/** CSV of all cell-centred fields: centroid, p, Ux/Uy/Uz, |U|. */
export function fieldsToCsv(points, cells, cellU, cellP) {
  const rows = cells.map((vids, c) => {
    const m = cellCentroid(points, vids);
    const u = cellU[c] || [0, 0, 0];
    return [c, m.x, m.y, m.z,
      cellP[c] === undefined ? '' : cellP[c],
      u[0], u[1], u[2], Math.hypot(u[0], u[1], u[2])].join(',');
  });
  return ['cell,cx,cy,cz,p,Ux,Uy,Uz,magU', ...rows].join('\n') + '\n';
}

/**
 * CSV of the cells cut by the plane `normal @ frac` (frac spans the face
 * centre projections, so 0/1 select the true boundary layers). Null when the
 * VTU carries no faces — the plane cannot be located without them.
 */
export function planeProfileCsv(points, cells, cellFaces, cellU, cellP, normal, frac) {
  const volumes = cellVolumes(points, cells, cellFaces);
  if (!volumes) return null;
  const len = Math.hypot(normal[0], normal[1], normal[2]) || 1;
  const nx = normal[0] / len, ny = normal[1] / len, nz = normal[2] / len;
  let lo = Infinity, hi = -Infinity;
  for (const rings of cellFaces) for (const ring of rings) {
    if (ring.length < 3) continue;
    const f = cellCentroid(points, ring);
    const p = f.x * nx + f.y * ny + f.z * nz;
    lo = Math.min(lo, p); hi = Math.max(hi, p);
  }
  const target = lo + (frac ?? 0.5) * (hi - lo || 1);
  const rows = [];
  cells.forEach((vids, c) => {
    const onPlane = cellFaces[c].some((ring) => {
      if (ring.length < 3) return false;
      const s = areaVector(points, ring);
      if (Math.abs(s.x * nx + s.y * ny + s.z * nz) < 1e-14) return false;
      const f = cellCentroid(points, ring);
      return Math.abs(f.x * nx + f.y * ny + f.z * nz - target)
        <= Math.cbrt(volumes[c]) * 0.3;
    });
    if (!onPlane) return;
    const m = cellCentroid(points, vids);
    const u = cellU[c] || [0, 0, 0];
    rows.push([m.x, m.y, m.z,
      cellP[c] === undefined ? '' : cellP[c],
      u[0], u[1], u[2], Math.hypot(u[0], u[1], u[2])].join(','));
  });
  return ['cx,cy,cz,p,Ux,Uy,Uz,magU', ...rows].join('\n') + '\n';
}
