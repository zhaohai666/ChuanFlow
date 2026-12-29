/**
 * 零依赖浏览器 DOM 冒烟测试 harness。
 *
 * 只用 Node 内建能力（node:http / node:child_process / node:fs / node:path /
 * node:os / 全局 fetch / 全局 WebSocket）驱动系统 Chrome 的 CDP，不引入任何
 * npm 包。组成：
 *   - startServer(distDir)  临时静态服务器托管 gui/frontend/dist（ES module
 *     经 file:// 会被 CORS 拦，必须 http 托管）
 *   - launchChrome()        headless Chrome + --remote-debugging-port=0，
 *     从 stderr 解析 DevTools ws 端口
 *   - connectCdp(port)      内建 WebSocket 的极简 CDP 客户端
 *   - newPage(...)          addScriptToEvaluateOnNewDocument 注入 Tauri mock
 *     后导航，等待应用就绪
 *   - defaultMockInvoke()   A 级冒烟用例所需的 __TAURI_INTERNALS__.invoke 假实现
 *   - withBrowser(fn)       便捷全生命周期封装
 *   - findKernelBinaries()  B 级真内核二进制定位（缺则抛 code='NO_KERNEL'）
 *   - openKernelPage()      绑定模式会话：CDP Runtime.addBinding 把 invoke
 *     转发到 Node，child_process 真跑内核（withKernelBrowser 是其回调封装）
 *
 * 找不到 Chrome 时 launchChrome 抛 code='NO_CHROME' 的可识别错误，调用方
 * （domSmoke.test.mjs）据此把全部用例降级为 skip。
 */

import http from 'node:http';
import fs from 'node:fs';
import os from 'node:os';
import path from 'node:path';
import { spawn, execFileSync } from 'node:child_process';
import { pathToFileURL } from 'node:url';

const HERE = path.dirname(new URL(import.meta.url).pathname);

const MIME = {
  '.html': 'text/html; charset=utf-8',
  '.js': 'text/javascript; charset=utf-8',
  '.mjs': 'text/javascript; charset=utf-8',
  '.css': 'text/css; charset=utf-8',
  '.json': 'application/json; charset=utf-8',
  '.svg': 'image/svg+xml',
  '.txt': 'text/plain; charset=utf-8',
};

/** 临时静态服务器：监听 127.0.0.1:0，返回 {port, url, close}。 */
export function startServer(distDir) {
  return new Promise((resolve, reject) => {
    const root = path.resolve(distDir);
    const server = http.createServer((req, res) => {
      try {
        const urlPath = decodeURIComponent(new URL(req.url, 'http://127.0.0.1').pathname);
        let file = path.normalize(path.join(root, urlPath === '/' ? '/index.html' : urlPath));
        if (!file.startsWith(root)) {
          res.writeHead(403).end('forbidden');
          return;
        }
        if (!fs.existsSync(file) || fs.statSync(file).isDirectory()) {
          res.writeHead(404).end('not found');
          return;
        }
        const body = fs.readFileSync(file);
        res.writeHead(200, {
          'Content-Type': MIME[path.extname(file).toLowerCase()] || 'application/octet-stream',
          'Cache-Control': 'no-store',
        });
        res.end(body);
      } catch (e) {
        res.writeHead(500).end(String(e));
      }
    });
    server.on('error', reject);
    server.listen(0, '127.0.0.1', () => {
      const { port } = server.address();
      resolve({
        port,
        url: `http://127.0.0.1:${port}/index.html`,
        close: () => new Promise((r) => server.close(r)),
      });
    });
  });
}

const CHROME_CANDIDATES = [
  '/Applications/Google Chrome.app/Contents/MacOS/Google Chrome',
  '/Applications/Chromium.app/Contents/MacOS/Chromium',
];

function findChromeExe() {
  const env = process.env.CHFLOW_CHROME;
  if (env) {
    if (fs.existsSync(env)) return env;
    const e = new Error(`CHFLOW_CHROME 指向的可执行文件不存在: ${env}`);
    e.code = 'NO_CHROME';
    throw e;
  }
  for (const p of CHROME_CANDIDATES) if (fs.existsSync(p)) return p;
  for (const bin of ['google-chrome', 'chromium', 'chromium-browser']) {
    try {
      const out = execFileSync('which', [bin], { encoding: 'utf8' }).trim();
      if (out && fs.existsSync(out)) return out;
    } catch { /* not on PATH */ }
  }
  const e = new Error('未找到 Chrome/Chromium 可执行文件（可用 CHFLOW_CHROME 指定）');
  e.code = 'NO_CHROME';
  throw e;
}

// SIGKILL 后 Chrome 的 helper 进程还会向 user-data-dir 异步写几拍，
// 裸 rmSync 会以 ENOTEMPTY 抢跑失败，把真正的启动错误盖掉——重试到
// helper 落盘为止（maxRetries 只对 ENOTEMPTY/EBUSY 这类竞态错误生效）。
function rmDir(dir) {
  fs.rmSync(dir, { recursive: true, force: true, maxRetries: 20, retryDelay: 100 });
}

/** 启动 headless Chrome（随机调试端口），返回 {port, kill}。 */
export async function launchChrome({ timeoutMs = 20000 } = {}) {
  const exe = findChromeExe();
  const userDataDir = fs.mkdtempSync(path.join(os.tmpdir(), 'chflow-dom-'));
  const child = spawn(exe, [
    '--headless=new',
    '--remote-debugging-port=0',
    // 受限容器/沙箱环境里 Chrome 的 OS 沙箱初始化会被拒绝（"sandbox
    // initialization failed" → GPU/网络进程崩溃退出）；需要时用环境变量
    // CHFLOW_CHROME_NO_SANDBOX=1 显式关闭，缺省行为不变。
    ...(process.env.CHFLOW_CHROME_NO_SANDBOX ? ['--no-sandbox'] : []),
    '--no-first-run',
    '--no-default-browser-check',
    '--disable-gpu',
    '--disable-dev-shm-usage',
    `--user-data-dir=${userDataDir}`,
    'about:blank',
  ], { stdio: ['ignore', 'pipe', 'pipe'] });

  let stderrBuf = '';
  let settled = false;
  const port = await new Promise((resolve, reject) => {
    const timer = setTimeout(() => {
      if (settled) return;
      settled = true;
      reject(new Error(`Chrome 启动超时（未解析到 DevTools 端口）。stderr: ${stderrBuf.slice(-500)}`));
    }, timeoutMs);
    const onData = (buf) => {
      stderrBuf += String(buf);
      const m = /DevTools listening on ws:\/\/127\.0\.0\.1:(\d+)\//.exec(stderrBuf);
      if (m && !settled) {
        settled = true;
        clearTimeout(timer);
        resolve(Number(m[1]));
      }
    };
    child.stderr.on('data', onData);
    child.stdout.on('data', onData);
    child.on('exit', (code) => {
      if (settled) return;
      settled = true;
      clearTimeout(timer);
      reject(new Error(`Chrome 提前退出（code ${code}）。stderr: ${stderrBuf.slice(-500)}`));
    });
  }).catch((e) => {
    child.kill('SIGKILL');
    rmDir(userDataDir);
    throw e;
  });

  return {
    port,
    kill: () => {
      try { child.kill('SIGKILL'); } catch { /* already gone */ }
      rmDir(userDataDir);
    },
  };
}

/** 极简 CDP 客户端：自增 id、await 响应、事件回调。 */
class Cdp {
  constructor(ws) {
    this.ws = ws;
    this.seq = 0;
    this.pending = new Map();
    this.eventHandlers = [];
    ws.addEventListener('message', (ev) => {
      let msg;
      try { msg = JSON.parse(String(ev.data)); } catch { return; }
      if (msg.id && this.pending.has(msg.id)) {
        const { resolve, reject } = this.pending.get(msg.id);
        this.pending.delete(msg.id);
        if (msg.error) reject(new Error(`${msg.method}: ${msg.error.message}`));
        else resolve(msg.result);
      } else if (msg.method) {
        for (const h of this.eventHandlers) {
          try { h(msg); } catch { /* 事件回调不许打断响应流 */ }
        }
      }
    });
    ws.addEventListener('close', () => {
      for (const { reject } of this.pending.values()) reject(new Error('CDP socket closed'));
      this.pending.clear();
    });
  }

  /** 注册 CDP 事件监听（Runtime.bindingCalled 等），返回取消函数。 */
  onEvent(handler) {
    this.eventHandlers.push(handler);
    return () => {
      const i = this.eventHandlers.indexOf(handler);
      if (i >= 0) this.eventHandlers.splice(i, 1);
    };
  }

  static async connect(webSocketUrl) {
    const ws = new WebSocket(webSocketUrl);
    await new Promise((resolve, reject) => {
      const timer = setTimeout(() => reject(new Error('CDP WebSocket 连接超时')), 10000);
      ws.addEventListener('open', () => { clearTimeout(timer); resolve(); }, { once: true });
      ws.addEventListener('error', (e) => { clearTimeout(timer); reject(new Error(`CDP WebSocket 错误: ${e.message || 'unknown'}`)); }, { once: true });
    });
    return new Cdp(ws);
  }

  send(method, params = {}) {
    const id = ++this.seq;
    return new Promise((resolve, reject) => {
      this.pending.set(id, { resolve, reject });
      this.ws.send(JSON.stringify({ id, method, params }));
    });
  }

  /** Runtime.evaluate（returnByValue + awaitPromise），返回可序列化结果。 */
  async evaluate(expression) {
    const r = await this.send('Runtime.evaluate', {
      expression, returnByValue: true, awaitPromise: true,
    });
    if (r.exceptionDetails) {
      const d = r.exceptionDetails;
      const text = d.exception?.description || d.text || 'page exception';
      throw new Error(`页内求值异常: ${String(text).split('\n')[0]}`);
    }
    return r.result?.value;
  }

  /** 轮询 evaluate 直到真值或超时。 */
  async waitFor(expression, timeoutMs = 5000, intervalMs = 100) {
    const deadline = Date.now() + timeoutMs;
    for (;;) {
      let ok = false;
      try { ok = await this.evaluate(expression); } catch { ok = false; }
      if (ok) return true;
      if (Date.now() > deadline) {
        throw new Error(`waitFor 超时（${timeoutMs}ms）: ${expression.slice(0, 120)}`);
      }
      await new Promise((r) => setTimeout(r, intervalMs));
    }
  }

  close() { try { this.ws.close(); } catch { /* noop */ } }
}

/** 连接调试端口，附着到唯一的 page target。
 *
 * 「DevTools listening」打在 stderr 只代表端口已绑定，/json 与 WS 握手线程
 * 还要再启动几拍——机器负载高时这段可超过 10s，一次性的 fetch/握手会间歇性
 * 超时。故整个「列 target → 开 WS」在截止时间内重试，每轮 fetch 自身限时 8s。 */
export async function connectCdp(port, { deadlineMs = 60000 } = {}) {
  const t0 = Date.now();
  for (;;) {
    try {
      const res = await fetch(`http://127.0.0.1:${port}/json/list`,
        { signal: AbortSignal.timeout(8000) });
      if (!res.ok) throw new Error(`/json/list HTTP ${res.status}`);
      const targets = await res.json();
      const page = targets.find((t) => t.type === 'page' && t.webSocketDebuggerUrl);
      if (!page) throw new Error('CDP /json/list 里没有 page target');
      return await Cdp.connect(page.webSocketDebuggerUrl);
    } catch (e) {
      if (Date.now() - t0 > deadlineMs) throw e;
      await new Promise((r) => setTimeout(r, 1000));
    }
  }
}

/** 应用就绪判据：文档完成 + 项目树渲染 + 状态区「就绪」文案。 */
export const READY_EXPR = `(function () {
  var tree = document.getElementById('projectTree');
  var st = document.getElementById('status');
  return document.readyState === 'complete'
    && !!tree && tree.querySelectorAll('.row').length > 0
    && !!st && /就绪/.test(st.textContent);
})()`;

/**
 * 生成注入页面的 __TAURI_INTERNALS__.invoke 假实现源码（同步函数源码）。
 * 返回值在页内求值为 `(cmd, args) => value` 形式的函数字符串。
 */
export async function defaultMockInvoke(distDir) {
  // 真实模板清单：直接 import 纯 ES module templates.js 取 TEMPLATE_IDS。
  const { TEMPLATE_IDS } = await import(pathToFileURL(path.join(distDir, 'templates.js')).href);
  const templates = TEMPLATE_IDS.map((id) => ({
    id, name: id, path: `tests/cases/${id}/case.dict`,
  }));
  // 最小合法 case 字典（read_text_file 兜底返回，前端可解析）。
  const caseDict = [
    '// mock minimal case',
    'solver { type steadyNetwork; }',
    'fluid { rho 850; mu 0.1; }',
    'nodes { A { pressure 3.0e4; } B { pressure 2.0e4; } E {} }',
    'pipes { P1 { from A; to E; length 20; diameter 0.02; } P2 { from E; to B; length 20; diameter 0.02; } }',
    'sources { S1 { node E; rate 1e-6; } }',
    'time { dt 0.01; endTime 1; reportEvery 1; }',
    '',
  ].join('\n');
  // 假瞬态求解输出（poll_job 对 transient 作业返回）：两帧样本，带 5.475 的
  // jetPumpOut / globalOut 输出面，驱动监测树的「喷射泵」「全局」两组。
  const transientOut = [
    '[chflow] transient: dt=0.5 endTime=1 steps=2',
    '[chflow] t 0',
    '[chflow] node A p 300000 alpha 0.5 hydrate 0',
    '[chflow] pipe P1 Q 1e-4',
    '[chflow] jetPumpOut J1 GPOWER 1.2 GSUCTION 0.4 GDIFFUSER 1.6 PPOWERIN 2.5e6 PPOWEROUT 2.4e6 PDIFFUSEROUT 2.45e6 DPPOWER 1e5 DPMIXTUBE 5e4 UTHROAT 30 USUCTIONIN 12 flowRatio 0.333 headRatio 2 efficiency 0.666 ICPOWER 0 ICSUCTION 0',
    '[chflow] globalOut RMLGT 1000 RMTOT0 1000 RMDEL 0 ABSMASSERR 0 RELMASSERR 0 NINTGR 0 VOLGBL 0 HT 0',
    '[chflow] t 0.5',
    '[chflow] node A p 295000 alpha 0.55 hydrate 0',
    '[chflow] pipe P1 Q 1.1e-4',
    '[chflow] jetPumpOut J1 GPOWER 1.3 GSUCTION 0.45 GDIFFUSER 1.75 PPOWERIN 2.4e6 PPOWEROUT 2.3e6 PDIFFUSEROUT 2.35e6 DPPOWER 1e5 DPMIXTUBE 5e4 UTHROAT 31 USUCTIONIN 13 flowRatio 0.346 headRatio 2 efficiency 0.692 ICPOWER 0 ICSUCTION 0',
    '[chflow] globalOut RMLGT 998 RMTOT0 1000 RMDEL -0.002 ABSMASSERR 0 RELMASSERR 0 NINTGR 1 VOLGBL 1e-12 HT 0.5',
    '[chflow] transient solved: steps=2',
    '',
  ].join('\n');
  // 5.673: 假 MPI AMR 输出（poll_job 对 mpi 作业返回）：一行 rank 账 + summary + refined + 分区聚合。
  const mpiOut = [
    '[chflow] MPI_AMR rank 0: ownedBefore 256 marked 256 weightBefore 6144 movedOut 128 movedIn 128 ownedAfter 256 markedAfter 128 weightAfter 3200',
    '[chflow] MPI_AMR rank 1: ownedBefore 256 marked 0 weightBefore 256 movedOut 128 movedIn 128 ownedAfter 256 markedAfter 128 weightAfter 3200',
    '[chflow] MPI_AMR summary np 2 coarseCells 512 selected 256 totalWeight 6400 weightAfterAll 6400 imbalBefore 24 imbalAfter 1 movedOut 256 movedIn 256 markedAfterTotal 256 weightConserved 1',
    '[chflow] MPI_AMR refined originalCells 512 selected 256 newCells 6400 newPoints 1881 newFaces 13632 internalFaces 12672 boundaryFaces 960 volume 1 volumeError 2.27e-13 boundaryArea 6 minVolume 8.138e-5',
    '[chflow] MPI_AMR distributedAggregate refinedCells 6400 sum 1 serialVolume 1 partitionError 2.9e-13',
    '',
  ].join('\n');
  // 假稳态求解输出（poll_job 返回，驱动 T14-03 监测曲线）。
  const steadyOut = [
    '[chflow] node A p 30000',
    '[chflow] node B p 20000',
    '[chflow] node E p 25000',
    '[chflow] pipe P1 Q 1e-6 v 0.0035 dp 5000 Re 1000 regime 3',
    '[chflow] pipe P2 Q 1e-6 v 0.0035 dp 5000 Re 1000 regime 3',
    '[chflow] steady solved: iterations=5 residual=1e-8 (converged)',
    '',
  ].join('\n');

  return `(function (cmd, args) {
    args = args || {};
    var vfs = (globalThis.__CHFLOW_VFS__ = globalThis.__CHFLOW_VFS__ || {});
    var TEMPLATES = ${JSON.stringify(templates)};
    var CASE_DICT = ${JSON.stringify(caseDict)};
    var STEADY_OUT = ${JSON.stringify(steadyOut)};
    var TRANSIENT_OUT = ${JSON.stringify(transientOut)};
    var MPI_OUT = ${JSON.stringify(mpiOut)};
    var MPI_ENGINES = [
      { key: 'mpiAmr', label: 'MPI 分布式 AMR（标记/负载迁移/分区聚合）', exe: '/mock/bin/chflow-3d-mpi-amr', exists: true },
      { key: 'mpiPiso', label: 'MPI PISO 瞬态单相', exe: '/mock/bin/chflow-3d-mpi-piso', exists: true },
      { key: 'mpiFlow', label: 'MPI flow 族并行求解', exe: '/mock/bin/chflow-3d-mpi-flow', exists: false },
    ];
    var ALL_ENGINES = (function () {
      var counts = [['1d', 6], ['3d', 93], ['other', 1], ['coupling', 4], ['pvt', 2]];
      var rows = [];
      counts.forEach(function (pair) {
        for (var i = 0; i < pair[1]; i++) {
          var name = pair[0] === '3d' && i === 0 ? 'chflow-3d-soot'
            : 'chflow-' + pair[0] + '-mock-' + i;
          rows.push({ bin: name, path: '/mock/bin/' + name,
            category: pair[0], exists: true });
        }
      });
      rows.sort(function (a, b) { return a.bin.localeCompare(b.bin); });
      return rows;
    })();
    var JOB_LABELS = (globalThis.__CHFLOW_JOB_LABELS__ =
      globalThis.__CHFLOW_JOB_LABELS__ || {});
    switch (cmd) {
      case 'default_engines':
        return ['/mock/bin/chflow-1d-steady', '/mock/bin/chflow-1d-transient',
          '/mock/bin/chflow-coupled-1d3d', '/mock/cases/coupled1d3d/case.dict',
          '/mock/bin/chflow-1d-twofluid', '/mock/bin/chflow-1d-nodal',
          '/mock/bin/chflow-pvt', '/mock/bin/chflow-piso-foam'];
      case 'three_d_engines': return [];
      case 'coupled_engines': return [];
      case 'all_engines': return ALL_ENGINES;
      case 'run_engine_text': {
        var calls = (globalThis.__CHFLOW_ENGINE_CALLS__ = globalThis.__CHFLOW_ENGINE_CALLS__ || []);
        calls.push({ exePath: args.exePath, caseText: args.caseText });
        return { ok: true, exit_code: 0, elapsed_ms: 7,
          stdout: '[chflow] mock engine ran ' + args.exePath, stderr: '' };
      }
      case 'resolve_engines_checked': return [];
      case 'case_templates': return TEMPLATES;
      case 'beggs_brill_boundaries': {
        var l = Number(args.lambda);
        return [316.0 * Math.pow(l, 0.302), 0.0009252 * Math.pow(l, -2.4684),
          0.1 * Math.pow(l, -1.4516), 0.5 * Math.pow(l, -6.738)];
      }
      case 'read_text_file': return vfs[args.path] != null ? vfs[args.path] : CASE_DICT;
      case 'write_text_file': vfs[args.path] = args.content; return null;
      case 'validate_case': return null;
      case 'start_case': {
        var seq = (globalThis.__CHFLOW_JOB_SEQ__ = (globalThis.__CHFLOW_JOB_SEQ__ || 0) + 1);
        JOB_LABELS[seq] = args.label;
        return seq;
      }
      case 'mpi_status': {
        var missing = globalThis.__CHFLOW_MPI_MISSING__ ? '' : '/mock/bin/mpiexec';
        return { mpiexec: missing, maxRanks: 6, engines: MPI_ENGINES };
      }
      case 'start_mpi_case': {
        var calls = (globalThis.__CHFLOW_MPI_CALLS__ = globalThis.__CHFLOW_MPI_CALLS__ || []);
        calls.push({ label: args.label, exePath: args.exePath, casePath: args.casePath,
          np: args.np, mpiexec: args.mpiexec });
        globalThis.__CHFLOW_MPI_LAST_NP__ = args.np;
        var mseq = (globalThis.__CHFLOW_JOB_SEQ__ = (globalThis.__CHFLOW_JOB_SEQ__ || 0) + 1);
        JOB_LABELS[mseq] = 'mpi';
        return mseq;
      }
      case 'run_case_texts': {
        return (args.texts || []).map(function (t) {
          var mD = /diameter\s+([0-9.eE+-]+)/.exec(t);
          var mR = /\brate\s+([0-9.eE+-]+)/.exec(t);
          var d = mD ? Number(mD[1]) : 0.02;
          var r = mR ? Number(mR[1]) : 1e-6;
          var dp = 5000 * (0.02 / d) * (r / 1e-6);
          var q = 1e-6 * (r / 1e-6) * (0.02 / d) * (0.02 / d);
          return { ok: true, summary: {
            converged: true, iterations: 4, residual: 1e-9,
            nodes: [{ name: 'A', p: 30000 }, { name: 'E', p: 25000 }, { name: 'B', p: 20000 }],
            pipes: [{ name: 'P1', q: q, dp: dp }, { name: 'P2', q: q, dp: dp * 0.5 }] } };
        });
      }
      case 'poll_job': {
        var lbl = JOB_LABELS[args.id];
        var mpiOut = MPI_OUT;
        if (lbl === 'mpi') {
          // 5.673b: the engine's self-reported comm size follows the requested np
          // unless a test pins __CHFLOW_MPI_FORCE_NP__ (launcher/engine mismatch).
          var repNp = globalThis.__CHFLOW_MPI_FORCE_NP__ || globalThis.__CHFLOW_MPI_LAST_NP__ || 2;
          mpiOut = MPI_OUT.replace('summary np 2 ', 'summary np ' + repNp + ' ');
        }
        var out = lbl === 'transient' ? TRANSIENT_OUT
          : lbl === 'mpi' ? mpiOut : STEADY_OUT;
        return { output: out, total: out.length, finished: true, exit: 0 };
      }
      case 'stop_job': return null;
      default: return null;
    }
  })`;
}

/** 组装注入脚本：mock invoke + 可选 localStorage 初值。 */
export async function buildMockScript(distDir, { storage = null } = {}) {
  const invokeSrc = await defaultMockInvoke(distDir);
  const storageLines = storage
    ? Object.entries(storage).map(([k, v]) =>
      `try { localStorage.setItem(${JSON.stringify(k)}, ${JSON.stringify(String(v))}); } catch (e) {}`).join('\n')
    : '';
  return `(() => {
${storageLines}
  globalThis.__TAURI_INTERNALS__ = { invoke: ${invokeSrc} };
})();`;
}

/**
 * 在已附着的 page target 上装载应用：Page.enable → 注入 mock → 导航 →
 * 等待就绪。返回 { cdp, url, reload }。
 */
export async function newPage(cdp, { url, mockInvoke, storage = null, distDir = null, readyTimeoutMs = 20000 }) {
  await cdp.send('Page.enable');
  const source = mockInvoke != null
    ? `(() => { globalThis.__TAURI_INTERNALS__ = { invoke: ${mockInvoke} }; })();`
    : await buildMockScript(distDir, { storage });
  await cdp.send('Page.addScriptToEvaluateOnNewDocument', { source });
  await cdp.send('Page.navigate', { url });
  await cdp.waitFor(READY_EXPR, readyTimeoutMs);
  return {
    cdp,
    url,
    reload: async () => {
      await cdp.send('Page.navigate', { url });
      await cdp.waitFor(READY_EXPR, readyTimeoutMs);
    },
  };
}

/** 便捷全生命周期：startServer → launchChrome → newPage → fn → 清理。 */
export async function withBrowser(fn, { distDir, storage = null } = {}) {
  const server = await startServer(distDir);
  let chrome = null;
  let cdp = null;
  try {
    chrome = await launchChrome();
    cdp = await connectCdp(chrome.port);
    const page = await newPage(cdp, { url: server.url, storage, distDir });
    return await fn(page, server.url);
  } finally {
    if (cdp) cdp.close();
    if (chrome) chrome.kill();
    await server.close();
  }
}

// ---------------------------------------------------------------------------
// B 级桥接：真内核转发（CDP Runtime.addBinding）
// ---------------------------------------------------------------------------

/**
 * 定位内核二进制目录。优先级：
 *   1. 环境变量 CHFLOW_KERNEL_DIR（直接指向含 chflow-1d-steady 的目录）；
 *   2. 仓库 build2/src/1d/apps → build/src/1d/apps（repoRoot 自动上溯）。
 * 找不到 chflow-1d-steady 或 chflow-1d-point-elements 时抛 code='NO_KERNEL'，
 * 调用方（domKernel.test.mjs）据此把 B 级用例降级为 skip（同 NO_CHROME 思路）。
 */
export function findKernelBinaries({ repoRoot } = {}) {
  const roots = [];
  if (process.env.CHFLOW_KERNEL_DIR) roots.push(process.env.CHFLOW_KERNEL_DIR);
  const base = repoRoot || path.resolve(HERE, '../../..');
  roots.push(path.join(base, 'build2/src/1d/apps'), path.join(base, 'build/src/1d/apps'));
  let dir = null;
  for (const r of roots) {
    if (fs.existsSync(path.join(r, 'chflow-1d-steady'))
      && fs.existsSync(path.join(r, 'chflow-1d-point-elements'))) { dir = r; break; }
  }
  if (!dir) {
    const e = new Error(`未找到内核二进制（CHFLOW_KERNEL_DIR 或 ${roots.join(' / ')}）`);
    e.code = 'NO_KERNEL';
    throw e;
  }
  const exe = (n) => (fs.existsSync(path.join(dir, n)) ? path.join(dir, n) : '');
  return {
    dir,
    repoRoot: base,
    steady: exe('chflow-1d-steady'),
    pointElements: exe('chflow-1d-point-elements'),
    transient: exe('chflow-1d-transient'),
    twofluid: exe('chflow-1d-twofluid'),
    nodal: exe('chflow-1d-nodal'),
    pvt: exe('chflow-pvt') || (fs.existsSync(path.join(base, 'build2/src/pvt/apps/chflow-pvt'))
      ? path.join(base, 'build2/src/pvt/apps/chflow-pvt') : ''),
    coupled: exe('chflow-coupled-1d3d') || (fs.existsSync(path.join(base, 'build2/src/coupling/apps/chflow-coupled-1d3d'))
      ? path.join(base, 'build2/src/coupling/apps/chflow-coupled-1d3d') : ''),
    threeD: fs.existsSync(path.join(base, 'build2/src/3d/apps/chflow-piso-foam'))
      ? path.join(base, 'build2/src/3d/apps/chflow-piso-foam') : '',
    coupledCase: path.join(base, 'tests/cases/coupled1d3d/case.dict'),
  };
}

/**
 * 打开一个「绑定模式」会话：真内核桥接的 server + Chrome + 已就绪页面。
 * 返回 { server, chrome, cdp, page, close }，供 node:test 的 before/after
 * 跨多条用例复用；withKernelBrowser 是它的回调式封装。
 */
export async function openKernelPage({ distDir, kernel = null }) {
  const k = kernel || findKernelBinaries({});
  const { TEMPLATE_IDS } = await import(pathToFileURL(path.join(distDir, 'templates.js')).href);
  const templates = TEMPLATE_IDS.map((id) => ({
    id, name: id, path: path.join(k.repoRoot, 'tests/cases', id, 'case.dict'),
  }));
  const server = await startServer(distDir);
  let chrome = null;
  let cdp = null;
  let off = null;
  const jobs = new Map();
  let jobSeq = 0;
  try {
    chrome = await launchChrome();
    cdp = await connectCdp(chrome.port);
    // Page.enable 是 addScriptToEvaluateOnNewDocument 生效的前提（与 newPage
    // 同款顺序），漏掉它注入脚本不会跑，invoke 会回落成「Tauri IPC 不可用」。
    await cdp.send('Page.enable');
    await cdp.send('Runtime.enable');
    await cdp.send('Runtime.addBinding', { name: '__chflowExec' });
    // 页内注入：Promise 版 invoke，把 (cmd,args) 序列化后经 binding 转给 Node。
    await cdp.send('Page.addScriptToEvaluateOnNewDocument', {
      source: `(() => {
        const pending = new Map();
        let seq = 0;
        globalThis.__chflowResolve = (rid, value, error) => {
          const p = pending.get(rid);
          if (!p) return;
          pending.delete(rid);
          if (error) p.reject(new Error(error)); else p.resolve(value);
        };
        globalThis.__TAURI_INTERNALS__ = {
          invoke: (cmd, args) => new Promise((resolve, reject) => {
            const rid = ++seq;
            pending.set(rid, { resolve, reject });
            try { window.__chflowExec(JSON.stringify({ rid, cmd, args: args || {} })); }
            catch (e) { pending.delete(rid); reject(e); }
          }),
        };
      })();`,
    });
    // Node 侧分发器：binding 事件 → 真执行 → evaluate 回传。
    const dispatch = async ({ rid, cmd, args }) => {
      let value = null;
      let error = null;
      try {
        value = await handleKernelInvoke(cmd, args || {}, { k, jobs, templates, nextJobId: () => ++jobSeq });
      } catch (e) {
        error = String(e && e.message || e);
      }
      await cdp.evaluate(`window.__chflowResolve && window.__chflowResolve(${rid}, `
        + `${JSON.stringify(value === undefined ? null : value)}, `
        + `${error == null ? 'null' : JSON.stringify(error)})`);
    };
    off = cdp.onEvent((msg) => {
      if (msg.method !== 'Runtime.bindingCalled' || msg.params?.name !== '__chflowExec') return;
      let payload = null;
      try { payload = JSON.parse(msg.params.payload); } catch { return; }
      dispatch(payload).catch(() => { /* 页面已导航，丢弃 */ });
    });
    await cdp.send('Page.navigate', { url: server.url });
    await cdp.waitFor(READY_EXPR, 20000);
    const page = {
      cdp,
      url: server.url,
      reload: async () => {
        await cdp.send('Page.navigate', { url: server.url });
        await cdp.waitFor(READY_EXPR, 20000);
      },
    };
    return {
      server, chrome, cdp, page, kernel: k,
      close: async () => {
        if (off) off();
        for (const j of jobs.values()) {
          try { j.child.kill('SIGKILL'); } catch { /* gone */ }
        }
        cdp.close();
        chrome.kill();
        await server.close();
      },
    };
  } catch (e) {
    if (off) off();
    if (cdp) cdp.close();
    if (chrome) chrome.kill();
    await server.close();
    throw e;
  }
}

/** 便捷全生命周期（绑定模式）：openKernelPage → fn → 清理。 */
export async function withKernelBrowser(fn, { distDir, kernel = null } = {}) {
  const s = await openKernelPage({ distDir, kernel });
  try {
    return await fn(s.page, s.url, s.kernel);
  } finally {
    await s.close();
  }
}

/** binding 模式的 Node 侧 invoke 实现（真内核 / 真文件系统）。 */
async function handleKernelInvoke(cmd, args, { k, jobs, templates, nextJobId }) {
  switch (cmd) {
    case 'default_engines':
      // 8 槽位契约与 Rust 端一致：steady/transient/coupled/coupledCase/
      // twofluid/nodal/pvt/threeD。paths[0]、paths[1] 必须非空。
      return [k.steady, k.transient, k.coupled, k.coupledCase,
        k.twofluid, k.nodal, k.pvt, k.threeD];
    case 'three_d_engines': return [];
    case 'coupled_engines': return [];
    // 引擎守卫：把真点元二进制交回 engines.pointElements（default_engines
    // 的 8 槽里没有它，只能走这条通道注入）。
    case 'resolve_engines_checked':
      return [
        { key: 'steady', path: k.steady, origin: 'dev' },
        { key: 'pointElements', path: k.pointElements, origin: 'dev' },
        { key: 'transient', path: k.transient, origin: 'dev' },
        { key: 'twofluid', path: k.twofluid, origin: 'dev' },
        { key: 'nodal', path: k.nodal, origin: 'dev' },
        { key: 'pvt', path: k.pvt, origin: 'dev' },
      ].filter((e) => e.path);
    case 'case_templates': return templates;
    case 'beggs_brill_boundaries': {
      const l = Number(args.lambda);
      return [316.0 * Math.pow(l, 0.302), 0.0009252 * Math.pow(l, -2.4684),
        0.1 * Math.pow(l, -1.4516), 0.5 * Math.pow(l, -6.738)];
    }
    case 'read_text_file':
      return fs.existsSync(args.path) ? fs.readFileSync(args.path, 'utf8') : '';
    case 'write_text_file':
      fs.writeFileSync(args.path, String(args.content ?? ''));
      return null;
    case 'validate_case': {
      // 真内核校验：把字典写进临时文件跑 chflow-1d-steady，退出码即判据；
      // 成功时从 "network: N nodes, M pipes" 行还原命令返回的形状。
      const tmp = path.join(os.tmpdir(), `chflow_b_validate_${Date.now()}_${Math.floor(Math.random() * 1e6)}.dict`);
      fs.writeFileSync(tmp, String(args.caseText ?? ''));
      try {
        const r = await runBinary(k.steady, [tmp]);
        const m = /network: (\d+) nodes, (\d+) pipes/.exec(r.out);
        if (r.code !== 0) {
          const errLine = r.out.split('\n').find((l) => /fatal|error|refus|must|need/i.test(l))
            || `内核退出码 ${r.code}`;
          throw new Error(errLine.replace('[chflow] ', '').trim());
        }
        return {
          nodes: Array.from({ length: m ? Number(m[1]) : 0 }),
          pipes: Array.from({ length: m ? Number(m[2]) : 0 }),
        };
      } finally {
        try { fs.unlinkSync(tmp); } catch { /* noop */ }
      }
    }
    case 'start_case': {
      const id = nextJobId();
      const job = { child: null, out: '', code: null };
      jobs.set(id, job);
      job.child = spawn(args.exePath, [args.casePath], { stdio: ['ignore', 'pipe', 'pipe'] });
      const onData = (buf) => { job.out += String(buf); };
      job.child.stdout.on('data', onData);
      job.child.stderr.on('data', onData);
      job.child.on('exit', (code) => { job.code = code == null ? -1 : code; });
      return id;
    }
    case 'poll_job': {
      const job = jobs.get(args.id);
      if (!job) return { output: '', total: 0, finished: true, exit: -1 };
      const offset = Number(args.offset) || 0;
      return {
        output: job.out.slice(offset),
        total: job.out.length,
        finished: job.code !== null,
        exit: job.code,
      };
    }
    case 'stop_job': {
      const job = jobs.get(args.id);
      if (job && job.child) { try { job.child.kill('SIGKILL'); } catch { /* gone */ } }
      return null;
    }
    default: return null;
  }
}

/** 一次性跑完一个二进制，收集 stdout+stderr 与退出码。 */
function runBinary(exe, argv) {
  return new Promise((resolve, reject) => {
    const child = spawn(exe, argv, { stdio: ['ignore', 'pipe', 'pipe'] });
    let out = '';
    child.stdout.on('data', (b) => { out += String(b); });
    child.stderr.on('data', (b) => { out += String(b); });
    child.on('error', reject);
    child.on('exit', (code) => resolve({ out, code: code == null ? -1 : code }));
  });
}
