/**
 * Pure helpers shared by the GUI and `node --test`. No DOM and no Tauri
 * imports here, so this file can be imported both by the WebView and by Node.
 */

/**
 * Lightweight validation of a simplified ChuanFlow dictionary. Mirrors the
 * Rust `parse_case_text` closely enough for live editor feedback. Supports
 * both `nodes\n{ ... }` and `nodes { A {...} }` layouts, and trailing `;` on
 * entries (the real dictionary style).
 */
export function validateCaseText(text) {
  const result = {
    valid: false,
    errors: [],
    nodes: [],
    pipes: [],
    sources: [],
  };
  if (typeof text !== 'string' || text.trim() === '') {
    result.errors.push('case 文本为空');
    return result;
  }
  // §5.301e: fold newlines inside entry braces (depth ≥ 2: entries and their
  // nested device blocks) so multi-line entries (a pipe whose statement list
  // wraps onto the next line — legal dict syntax the kernel accepts, e.g.
  // steadyEquipmentValve) parse the same as single-line ones. Also merges a
  // standalone `NAME` line with its brace-only next line (`NAME\n{` →
  // `NAME {`, e.g. transientValve). Inline comments are stripped first (the
  // kernel accepts `key value; // tail` inside entries, e.g.
  // transientBlowdown) so a `//`-tail brace never skews the depth.
  // Section-level (depth 1) newlines are kept: the line-oriented scanner
  // still anchors section headers and one entry per line.
  {
    const stripped = text
      .split('\n')
      .map((l) => {
        const cut = l.search(/(?:\/\/|#)/);
        return cut >= 0 ? l.slice(0, cut) : l;
      })
      .join('\n');
    let out = '';
    let depth = 0;
    for (const ch of stripped) {
      if (ch === '{') {
        const trimmed = out.trimEnd();
        if (trimmed !== out) out = trimmed;
        if (out.endsWith('\n')) {
          const head = out.slice(0, -1);
          const last = head.split(/[\s]+/).pop() || '';
          const isIdent = /^[A-Za-z_]\w*$/.test(last);
          if (isIdent) out = head + ' ';
        }
        depth += 1;
        out += ch;
      } else if (ch === '}') {
        depth = Math.max(0, depth - 1);
        out += ch;
      } else {
        out += depth > 1 && ch === '\n' ? ' ' : ch;
      }
    }
    text = out;
  }

  function addEntry(section, name, body) {
    const kv = {};
    for (const stmt of body.split(';')) {
      const t = stmt.trim();
      if (!t) continue;
      const parts = t.split(/\s+/);
      kv[parts[0]] = parts.slice(1).join(' ');
    }
    if (section === 'nodes') {
      // §5.301f: transient dicts also declare `fixedPressure` terminals and
      // tank nodes (volume/bulkModulus/liquidFraction, e.g.
      // transientBlowdown) — map a fixed-pressure terminal onto the editor's
      // pressure field; tank keys stay in kv for the caller to degrade honestly.
      const pRaw = kv.pressure != null ? kv.pressure : kv.fixedPressure;
      const pressure = pRaw != null && Number.isFinite(Number(pRaw)) ? Number(pRaw) : null;
      result.nodes.push({
        name,
        pressure,
        tank: kv.volume != null || kv.bulkModulus != null || kv.liquidFraction != null,
      });
    } else if (section === 'pipes') {
      result.pipes.push({ name, from: kv.from, to: kv.to });
    } else {
      // Real case style: `well1 { node A; rate ...; }`; simplified GUI style
      // omits `node` and uses the entry name as the node.
      result.sources.push({ node: kv.node || name, rate: Number(kv.rate || 0) });
    }
  }

  let section = null;
  for (const raw of text.split('\n')) {
    const line = raw.replace(/\/\/.*$/, '').replace(/#.*$/, '').trim();
    if (!line || line === '{') continue;
    if (line === '}') {
      section = null;
      continue;
    }

    const head = line.match(/^(nodes|pipes|sources)\b\s*\{?(.*)$/);
    if (head) {
      section = head[1];
      const sectionBraced = head[0].includes('{'); // this line opened the block
      const rest = head[2];
      // Every `NAME { ... }` that begins on this line is one entry, whether or
      // not the whole section fits on this line.
      for (const em of rest.matchAll(/([A-Za-z_]\w*)\s*\{([^}]*)\}\s*;?/g)) {
        addEntry(section, em[1], em[2]);
      }
      // §5.428: the section is finished ONLY when the brace depth opened here
      // returns to 0 on this line. A header with its first entry on the same
      // line (`nodes { W {};` then more entries below) leaves the section
      // brace still open (depth 1), so we must NOT close it -- otherwise every
      // following entry is orphaned (section=null) and silently dropped, even
      // though the kernel parses them all.
      let bal = sectionBraced ? 1 : 0;
      for (const ch of rest) {
        if (ch === '{') bal += 1;
        else if (ch === '}') bal -= 1;
      }
      if (sectionBraced && bal <= 0) section = null; // a full single-line block
      continue;
    }
    if (!section) continue;

    const em = line.match(/^([A-Za-z_]\w*)\s*\{([^}]*)\}\s*;?\s*$/);
    if (!em) {
      // Nested sub-blocks (controllers / leak / tracerInjection / insulation)
      // break the single-depth match: strip them once, then retry. The entry
      // itself is the only remaining brace pair, so a clean match here means
      // the line is an entry with device blocks, not a parse error.
      const stripped = line.replace(/([A-Za-z_]\w*)\s*\{([^{}]*)\}\s*;?/g, ' ');
      const em2 = stripped.match(/^([A-Za-z_]\w*)\s*\{([^{}]*)\}\s*;?\s*$/);
      if (!em2) {
        result.errors.push(`无法解析条目: ${line}`);
        continue;
      }
      addEntry(section, em2[1], em2[2]);
      continue;
    }
    addEntry(section, em[1], em[2]);
  }

  if (result.nodes.length === 0) result.errors.push('缺少 nodes 块');
  if (result.pipes.length === 0) result.errors.push('缺少 pipes 块');
  const names = new Set(result.nodes.map((n) => n.name));
  for (const p of result.pipes) {
    if (!names.has(p.from)) result.errors.push(`管 ${p.name} 起点 ${p.from} 不存在`);
    if (!names.has(p.to)) result.errors.push(`管 ${p.name} 终点 ${p.to} 不存在`);
  }
  result.valid = result.errors.length === 0;
  return result;
}

/** Map values to bar heights (0..maxHeight), normalised by the largest |value|. */
export function toBarHeights(values, maxHeight = 100) {
  if (!Array.isArray(values) || values.length === 0) return [];
  const peak = Math.max(0, ...values.map((v) => Math.abs(Number(v) || 0)));
  if (peak === 0) return values.map(() => 0);
  return values.map((v) => (Math.abs(Number(v) || 0) / peak) * maxHeight);
}

/** Map values to an SVG `x,y x,y ...` polyline string inside width x height. */
export function toLinePoints(values, width, height, maxValue) {
  if (!Array.isArray(values) || values.length === 0) return '';
  const nums = values.map((v) => Number(v) || 0);
  const hi = maxValue !== undefined ? Number(maxValue) : Math.max(...nums);
  const lo = Math.min(0, ...nums);
  const span = hi - lo || 1;
  const step = nums.length === 1 ? 0 : width / (nums.length - 1);
  return nums
    .map((v, i) => {
      const x = i * step;
      const y = height - ((v - lo) / span) * height;
      return `${x.toFixed(2)},${y.toFixed(2)}`;
    })
    .join(' ');
}

/**
 * Map transient samples onto an SVG polyline using the real time `t` as the
 * horizontal axis (samples may be non-uniformly spaced). `valueOf(sample)`
 * selects the series (pressure / alpha / hydrate / flow for a given name).
 * Returns `{ points, min, max, tMin, tMax }` so the caller can draw axes.
 */
export function toTimeSeriesPoints(samples, valueOf, width, height) {
  const empty = { points: '', min: 0, max: 0, tMin: 0, tMax: 0 };
  if (!Array.isArray(samples) || samples.length === 0) return empty;
  const pairs = samples
    .map((s) => ({ t: Number(s.t), v: Number(valueOf(s)) }))
    .filter((p) => Number.isFinite(p.t) && Number.isFinite(p.v));
  if (pairs.length === 0) return empty;
  const tMin = Math.min(...pairs.map((p) => p.t));
  const tMax = Math.max(...pairs.map((p) => p.t));
  const min = Math.min(0, ...pairs.map((p) => p.v));
  const max = Math.max(...pairs.map((p) => p.v));
  const tSpan = tMax - tMin || 1;
  const vSpan = max - min || 1;
  const points = pairs
    .map((p) => {
      const x = ((p.t - tMin) / tSpan) * width;
      const y = height - ((p.v - min) / vSpan) * height;
      return `${x.toFixed(2)},${y.toFixed(2)}`;
    })
    .join(' ');
  return { points, min, max, tMin, tMax };
}
