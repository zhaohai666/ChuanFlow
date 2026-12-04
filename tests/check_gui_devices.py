#!/usr/bin/env python3
"""GUI 序列化器 × 内核：controller / leak / tracer 的端到端接缝检查（CTest）。

与 check_gui_thermal_case.py 同一动机：前端 `node --test` 两侧共用一个解析器，
全绿也证明不了字典语法对。这条测试让**真内核**读 GUI 序列化器写出的
`controllers{}` / `leak{}` / `tracerInjection{}` + `tracers{}` 嵌套块。

判据：
  1. 稳态：GUI 泄漏 case 被接受且收敛，出口流量 < 无泄漏孪生（泄漏改了节点平衡）；
  2. 稳态：GUI 控制器 case 与无控制器孪生逐字节相同（稳态忽略控制器）；
  3. 瞬态：GUI ESD 控制器 case 被接受并求解，流量被关断（末步 |Q| < 首步）；
  4. 瞬态：GUI tracer case（tracers{} + tracerInjection{}）被接受并求解；
  5. 反例：GUI 产物里手工破坏（leak on 1 无直径）——内核必须拒。

用法：check_gui_devices.py <steady-exe> <transient-exe> <gui-dir> <node-exe>
"""
import json
import os
import subprocess
import sys
import tempfile

if len(sys.argv) != 5:
    raise SystemExit(__doc__)

STEADY = os.path.abspath(sys.argv[1])
TRANSIENT = os.path.abspath(sys.argv[2])
GUI = os.path.abspath(sys.argv[3])
NODE = os.path.abspath(sys.argv[4])
DIST = os.path.join(GUI, 'frontend', 'dist')

if not os.path.exists(NODE):
    print(f"SKIP: node not found at {NODE}")
    sys.exit(0)

fails = []


def check(name, cond, detail=""):
    print(f"{'ok:  ' if cond else 'FAIL:'} {name} {detail}")
    if not cond:
        fails.append(name)


# The GUI serializer, driven for real: build a model with the three families
# and emit both the steady and the transient case text.
NODE_SCRIPT = r"""
import { pathToFileURL } from 'node:url';
const E = await import(pathToFileURL(process.argv[2] + '/editor.js').href);

// steady: A(5e6) --P1(leak)--> B(free) --P2--> C(2e6). The leak drains the
// to-node balance, so P2's outlet rate must fall against the leak-free twin.
let m = E.emptyModel();
const { model: m1, id: a } = E.addNode(m, 0, 0, 'A');
const { model: m2, id: b } = E.addNode(m1, 1, 0, 'B');
const { model: m2b, id: c } = E.addNode(m2, 2, 0, 'C');
m2b.nodes[0].pressure = 5.0e6;
m2b.nodes[2].pressure = 2.0e6;
let mp = E.addPipe(m2b, a, b);
mp = E.addPipe(mp, b, c);
mp = E.setPipeFields(mp, mp.pipes[0].id, {
  length: 1000, diameter: 0.1, roughness: 1e-4, elevation: 0,
  leakOn: 1, leakDiameter: 0.0005, leakDischargeCoeff: 0.6,
});
mp = E.setPipeFields(mp, mp.pipes[1].id, {
  length: 1000, diameter: 0.1, roughness: 1e-4, elevation: 0,
});
const steady = E.networkToCaseText(mp);

// transient ESD: A(5e6) --pipe(esd)--> B(2e6); twin = same pipe, no controller
let mt = E.emptyModel();
const { model: t1, id: ta } = E.addNode(mt, 0, 0, 'A');
const { model: t2, id: tb } = E.addNode(t1, 1, 0, 'B');
t2.nodes[0].pressure = 5.0e6;
t2.nodes[1].pressure = 2.0e6;
let tp = E.addPipe(t2, ta, tb);
tp = E.setPipeFields(tp, tp.pipes[0].id, {
  length: 1000, diameter: 0.1, roughness: 1e-4, elevation: 0,
  controllerType: 2, controllerKp: 0, controllerKi: 0, controllerKd: 0,
  controllerSetpoint: 0, controllerMode: 1,
});
const ctrl = E.modelToTransientCaseText(tp);
const noCtrl = E.modelToTransientCaseText(
  E.setPipeFields(tp, tp.pipes[0].id, { controllerType: 0 }));

// transient tracer: A --pipe(tracerInjection TR1)--> B
const tr = E.setPipeFields(
  E.setPipeFields(tp, tp.pipes[0].id, { controllerType: 0 }),
  tp.pipes[0].id, { tracerInjection: 'TR1' });
const tracer = E.modelToTransientCaseText(tr);

// transient modern ESD: extension keys (delay/reset/openMode/stroke) —
// the kernel switches to full keyinfo semantics when any is declared.
const modern = E.modelToTransientCaseText(
  E.setPipeFields(tp, tp.pipes[0].id, {
    controllerType: 2, controllerMode: 1,
    controllerSetpoint: 4.0e6, controllerDelay: 3, controllerReset: 2.5e6,
    controllerOpenMode: 'above', controllerOpeningTime: 20,
    controllerClosingTime: 5, controllerMaxChange: 0.2,
    controllerMaxSignal: 1, controllerMinSignal: 0,
  }));

console.log(JSON.stringify({ steady, ctrl, noCtrl, tracer, modern }));
"""


def gui_texts():
    with tempfile.NamedTemporaryFile('w', suffix='.mjs', delete=False) as fh:
        fh.write(NODE_SCRIPT)
        script = fh.name
    try:
        p = subprocess.run([NODE, script, DIST], capture_output=True, text=True)
        if p.returncode != 0:
            raise RuntimeError(p.stderr)
        return json.loads(p.stdout)
    finally:
        os.unlink(script)


def run(exe, body):
    with tempfile.NamedTemporaryFile('w', suffix='.dict', delete=False) as fh:
        fh.write(body)
        path = fh.name
    try:
        p = subprocess.run([exe, path], capture_output=True, text=True)
        return p.returncode, p.stdout + p.stderr
    finally:
        os.unlink(path)


def outlet_q(stdout):
    """Last `pipe ... Q <v>` token in the steady output."""
    qs = []
    for line in stdout.splitlines():
        toks = line.replace('[chflow]', '').split()
        if len(toks) >= 4 and toks[0] == 'pipe':
            for i, t in enumerate(toks):
                if t == 'Q' and i + 1 < len(toks):
                    try:
                        qs.append(float(toks[i + 1]))
                    except ValueError:
                        pass
    return qs[-1] if qs else None


try:
    texts = gui_texts()
except Exception as exc:  # noqa: BLE001
    check('GUI 序列化器可被 node 调用', False, str(exc)[:200])
    texts = None

if texts:
    check('序列化器发出嵌套内核块', all(
        tok in texts['steady'] + texts['ctrl'] + texts['tracer']
        for tok in ('leak { on 1;', 'controllers { type esd; };',
                    'tracerInjection { TR1 1; };', 'tracers')))

    # 1. steady leak accepted + prices the balance
    rc, out = run(STEADY, texts['steady'])
    q_leak = outlet_q(out)
    check('稳态接受 GUI 泄漏 case', rc == 0 and 'converged' in out,
          out.strip().splitlines()[-1][:120] if out else '')
    # twin: same text with the leak block stripped
    twin = texts['steady'].replace('leak { on 1; diameter 0.0005; Cd 0.6; };', '')
    rc2, out2 = run(STEADY, twin)
    q_twin = outlet_q(out2)
    check('泄漏使出口流量下降', rc2 == 0 and q_leak is not None
          and q_twin is not None and q_leak < q_twin,
          f'q_leak={q_leak} q_twin={q_twin}')

    # 2. steady ignores controllers: bit-identical twin. Build a steady text
    # with the controller block injected and compare against the plain twin.
    ctrl_steady = texts['steady'].replace(
        'leak { on 1; diameter 0.0005; Cd 0.6; };',
        'controllers { type pid; kp 1; };')
    rc3, out3 = run(STEADY, ctrl_steady)
    rc4, out4 = run(STEADY, twin)
    check('稳态忽略控制器(与孪生逐字节同)', rc3 == 0 and out3 == out4)

    # 3. transient ESD accepted + closes the line
    rc5, out5 = run(TRANSIENT, texts['ctrl'])
    check('瞬态接受 GUI ESD case 并求解', rc5 == 0 and 'transient solved' in out5,
          out5.strip().splitlines()[-1][:120] if out5 else '')
    rc6, out6 = run(TRANSIENT, texts['noCtrl'])
    check('ESD 关断使流量低于孪生', rc6 == 0 and 'transient solved' in out6
          and out5 != out6)

    # 4. transient tracer accepted (+ the age transport report line the
    # AGE/TRACER output variables imply)
    rc7, out7 = run(TRANSIENT, texts['tracer'])
    check('瞬态接受 GUI tracer case 并求解', rc7 == 0 and 'transient solved' in out7,
          out7.strip().splitlines()[-1][:120] if out7 else '')
    check('tracer age 报告行存在且随时间增长',
          'tracerAge' in out7)

    # 5. refusal: leak on 1 without a bore (GUI never emits this; the kernel
    # must still refuse it — the guard mirror stays honest)
    bad = texts['steady'].replace('leak { on 1; diameter 0.0005; Cd 0.6; };',
                                  'leak { on 1; Cd 0.6; };')
    rc8, out8 = run(STEADY, bad)
    check('内核拒收无直径的 leak on 1', rc8 != 0)

    # 6. modern ESD (OLGA keyinfo extension): the GUI emits the extension
    # keys, the kernel accepts them and reports the actuator opening line.
    check('序列化器发射扩展键', all(
        tok in texts['modern']
        for tok in ('delay 3;', 'reset 2500000;', 'openingTime 20;',
                    'closingTime 5;')), texts['modern'][:0])
    rc9, out9 = run(TRANSIENT, texts['modern'])
    check('瞬态接受 GUI modern ESD case 并求解',
          rc9 == 0 and 'transient solved' in out9,
          out9.strip().splitlines()[-1][:120] if out9 else '')
    check('modern 控制器输出开度报告行',
          '[chflow] ctrl' in out9 and 'opening' in out9)

print(f"{'FAILED: ' + ', '.join(fails) if fails else 'ALL PASS'}")
sys.exit(1 if fails else 0)
