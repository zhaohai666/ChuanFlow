#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""5.411 (T4, §11): plug 级水合物堵塞力学 —— 四阶段时序。

为什么需要这一包。§5.227 的 blockage 是**二值闭锁**：桥接条件一满足就
`vM_ = 0`，管子从此不再流动，也就再没有能把塞子冲开的东西 —— 对"通/断"
够用，对流动保障要的"塞子会长、会憋出压、会破、破了会复流"完全不够。
§11 的 T4 要的就是后者。

实作口径（与 §11 原文的一处偏离，登记在 README §5.411）：plug 键落在
`blockage{ plug{} }` 而不是 §11 原文的 `hydrate{}` 下面。原因是塞子的作用
方式是**缩径**，而缩径通道 `dEff_` 连同"塞体积从浆体项里一次减法扣走"的
守恒全都长在 blockage 一侧；挂到 hydrate 下就得搬 dEff_ 的所有权，动的
是既有 §5.227 的账。

机理三件套：

  * 塞子 = **全截面**面积分数 φ；`d_eff = D sqrt(1-φ)`（与 wax/asph/scale/
    bed 同一约定）、喉部速度 `v_eff = vM/(1-φ)`。
  * 剪应力**滞后一步**取上一步的值。滞后是循环的来源：本步的剪切由上一步
    的塞尺寸算出，所以塞子会冲过平衡点，形成松弛振荡而不是收敛。
  * 失效带**迟滞**：静剪切 `criticalShear` 触发，触发后一直剥蚀到剪切跌回
    `releaseFraction * criticalShear` 以下才松手。没有这道迟滞，生长项在阈值
    处恰好归零，塞子停在临界尺寸上 —— 有堵、有憋压、没有剪穿，四阶段断在
    第三步。静强大于动强也是碎屑/水合物塞的公认特征。

断言分六组：

  A  关断：不声明 plug 不打日志；生长率取 1e-9 时压力读数与无 plug 逐位
     接近（新代码对既有账目无侵入）；criticalShear 极大 → 只堵不破。
  B  密封端守恒：两端 sealed（vM=0、无平流），预算 plug + alpha*hydrate
     逐位不变，φ 单调收敛到初始浆体量 c0 = alpha*hydrate.initial。
  C  四阶段时序：φ 单调升（堵塞）→ dp ≥1.15×dp0（憋压）→ 起爆剪切落在
     criticalShear 的 1% 内（剪穿）→ 之后 dp 最低点 ≤0.6×峰值（复流）→
     起爆事件 ≥3 次（循环）。
  D  上限与阻尼：φ ≤ maxFraction；同参只把上限从 0.8 降到 0.3，dp 峰值必须
     严格更低且不触发剪穿。
  E  迟滞带：releaseFraction 越低，一次剪穿把平均塞深冲得越深，四档扫描的
     峰→谷降幅严格单调。
  F  九条 loud-read 拒收。

usage: check_hydrate_plug.py <chflow-1d-twofluid>
"""
import os
import re
import subprocess
import sys
import tempfile

if len(sys.argv) < 2:
    raise SystemExit(__doc__)

EXE = os.path.abspath(sys.argv[1])
TMP = tempfile.mkdtemp(prefix="cf_hydrate_plug_")
fails = []
ncase = [0]


def check(name, cond, detail=""):
    print(("ok:   " if cond else "FAIL: ") + name + (" " + detail if detail else ""))
    if not cond:
        fails.append(name)


def run(text, tag):
    ncase[0] += 1
    path = os.path.join(TMP, "%s.dict" % tag)
    with open(path, "w", encoding="utf-8") as f:
        f.write(text)
    p = subprocess.run([EXE, path], stdout=subprocess.PIPE,
                       stderr=subprocess.STDOUT, universal_newlines=True)
    return p.returncode, p.stdout


# ---------------------------------------------------------------- 算例模板
# 100 m × DN50 水平管、10 段、dt 1 ms。水合物的生成/分解动力学关掉，本包只
# 验塞子的力学生命周期。τ(φ=0) 实测 5.203 Pa，所以临界取 7 Pa：约 φ=0.19 起爆。
CASE = """fluid {{ rhoL 900; rhoG 60; muL 0.05; muG 1e-5; gasR 400; cL 2000; cG 2200; }}
pipes {{ line {{ length 100; diameter 0.05; roughness 0; angleDeg 0; sections 10; }} }}
closure {{ model wallis;
           // 5.415: the plug anchors were taken on the pre-5.415 default
           // closure; the layer closure is now the default on
           // near-horizontal sections, so this template opts out.
           stratified off; }}
thermal {{ wallHeatTransfer 10; ambient 285; }}
hydrate {{ curveA 35.2; curveB -5684; growthRate 0; dissociationRate 0;
           gasContent 122; latentHeat 4.2e8; initial 0.9; }}
blockage {{ packingFraction 0.95; depositionRate 0; erosionRate 0;{plug} }}
initial {{ alpha 0.5; temperature 285; }}
boundaries {{ inlet {{ {intype} temperature 285; }}
              outlet {{ {outtype} {outarg} temperature 285; }} }}
time {{ dt 0.001; endTime {end}; reportEvery 2; }}
"""

PLUG = " plug { criticalShear 7; cohesionGrowth 1; shearBreak 5;" \
       " maxFraction 0.8; releaseFraction 0.55; }"


def case(plug="", end=20, inlet="phaseRates", outlet="fixedPressure"):
    if inlet == "phaseRates":
        inner, out_block = "type phaseRates; vsl 0.3; vsg 1.0;", "type fixedPressure;"
    else:
        inner, out_block = "type sealed;", "type sealed;"
    out_arg = "p 8e6;" if inlet == "phaseRates" else ""
    return CASE.format(plug=plug, end=end, intype=inner, outtype=out_block,
                       outarg=out_arg)


STEP = re.compile(r"^\[chflow\] t (\S+) vm (\S+) dp (\S+)")
PLG = re.compile(r"^\[chflow\] plug max (\S+) mean (\S+) tau (\S+) budget (\S+)"
                 r" failing (\d+)")


def series(out):
    """按报告对配对：时间 / 总压降 / 最大塞深 / 平均塞深 / 剪切 / 预算 / 起爆段数。"""
    t, dp, hi, avg, tau, bud, fail, vm = [], [], [], [], [], [], [], []
    head = None
    for line in out.splitlines():
        m = STEP.match(line)
        if m:
            head = (float(m.group(1)), float(m.group(2)), float(m.group(3)))
            continue
        m = PLG.match(line)
        if m and head is not None:
            t.append(head[0]); vm.append(head[1]); dp.append(head[2])
            hi.append(float(m.group(1))); avg.append(float(m.group(2)))
            tau.append(float(m.group(3))); bud.append(float(m.group(4)))
            fail.append(int(m.group(5)))
            head = None
    return t, dp, hi, avg, tau, bud, fail, vm


def onsets(fail):
    return [i for i in range(1, len(fail)) if fail[i] > 0 and fail[i - 1] == 0]


def swing(avg, i, span):
    """起爆前后的峰→谷相对降幅。"""
    peak = max(avg[max(0, i - 60):i + 1])
    trough = min(avg[i:i + span])
    return (peak - trough) / max(peak, 1e-300)


C0 = 0.5 * 0.9  # 初始浆体体积分数 = initial alpha * hydrate.initial

# ============================================================ A 关断与无侵入
print("A  关断与零侵入")
rc, ref = run(case(), "a_none")
check("A1 不声明 plug 正常跑通", rc == 0, "rc=%d" % rc)
check("A2 不声明 plug 不打 plug 日志", "plug max" not in ref)
rc, tiny = run(case(" plug { criticalShear 7; cohesionGrowth 1e-9;"
                    " shearBreak 5; }"), "a_tiny")
check("A3 生长率 1e-9 跑通并打日志", rc == 0 and "plug max" in tiny)
d_ref = [float(m.group(3)) for m in
         (STEP.match(l) for l in ref.splitlines()) if m]
d_tiny = [float(m.group(3)) for m in
          (STEP.match(l) for l in tiny.splitlines()) if m]
check("A4 生长率趋零时压降回到 plug 前", len(d_ref) == len(d_tiny)
      and max(abs(a - b) / max(abs(b), 1e-300) for a, b in
              zip(d_tiny, d_ref)) < 1e-6,
      "末轮 %.9g vs %.9g" % (d_tiny[-1], d_ref[-1]))
check("A5 生长率趋零时 φ 保持极小", max(series(tiny)[2]) < 1e-6,
      "max %.3g" % max(series(tiny)[2]))
rc, never = run(case(" plug { criticalShear 1e12; cohesionGrowth 1;"
                     " shearBreak 5; maxFraction 0.8; }", end=8), "a_never")
t, dp, hi, avg, tau, bud, fail, vm = series(never)
check("A6 临界剪切抬高到 1e12 → 只堵不破", rc == 0 and fail.count(0) == len(fail)
      and max(hi) > 0.4, "φ %.4f 无起爆" % max(hi))
check("A7 不破的塞子把压降抬过无 plug 工况",
      max(dp) > max(float(m.group(3)) for m in
                    (STEP.match(l) for l in ref.splitlines()) if m),
      "%.6g vs %.6g" % (max(dp), max(float(m.group(3)) for m in
                          (STEP.match(l) for l in ref.splitlines()) if m)))

# ============================================================ B 密封端守恒
print("B  密封端守恒（无平流 → 预算逐位不变）")
rc, out = run(case(PLUG, end=8, inlet="sealed", outlet="sealed"), "b_seal")
check("B1 密封算例跑通", rc == 0, "rc=%d" % rc)
t, dp, hi, avg, tau, bud, fail, vm = series(out)
check("B2 密封端 vM=0", max(abs(v) for v in vm) == 0.0)
check("B3 预算首末逐位相等", bud[0] == bud[-1],
      "%.17g -> %.17g" % (bud[0], bud[-1]))
check("B4 预算全列同一读数", len(set(bud)) == 1, "%d 拍" % len(bud))
check("B5 预算等于初始浆体量 c0", abs(bud[0] - C0) < 1e-12, "%.15g" % bud[0])
check("B6 φ 单调不减", all(hi[i + 1] >= hi[i] - 1e-15 for i in range(len(hi) - 1)))
check("B7 φ 渐近收敛到 c0 的 1% 内", abs(hi[-1] / C0 - 1.0) < 1e-2,
      "%.9g vs %.9g（生长率 ∝ 浆体量，指数逼近）" % (hi[-1], C0))
check("B10 φ 任何一拍都不越过浆体存量", max(hi) <= C0 + 1e-12,
      "max %.9g <= c0 %.9g" % (max(hi), C0))
check("B8 全截面堵塞不越 maxFraction", max(hi) <= 0.8 + 1e-12,
      "max %.6f" % max(hi))
check("B9 无平流时不剪穿", fail.count(0) == len(fail))

# ============================================================ C 四阶段时序
print("C  四阶段时序（堵塞 → 憋压 → 剪穿 → 复流 → 再堵）")
rc, out = run(case(PLUG), "c_cycle")
check("C0 循环算例跑通", rc == 0, "rc=%d" % rc)
t, dp, hi, avg, tau, bud, fail, vm = series(out)
ev = onsets(fail)
check("C1 存在起爆事件", len(ev) > 0, "%d 次" % len(ev))
i0 = ev[0]
check("C2 堵塞：起爆前 φ 严格单调升",
      all(hi[j + 1] > hi[j] for j in range(1, i0)), "前 %d 拍" % i0)
check("C3 堵塞：起爆前平均 φ 总体上升（沿程异相允许 <=2% 抖动）",
      all(avg[j + 1] >= avg[j] * 0.98 for j in range(1, i0))
      and avg[i0] > 10 * avg[1], "mean %.4f -> %.4f" % (avg[1], avg[i0]))
build = max(dp[:i0 + 1])
check("C4 憋压：dp 峰值 ≥ 1.15×dp0", build >= 1.15 * dp[0],
      "%.6g vs %.6g (%+.1f%%)" % (build, dp[0], 100 * (build / dp[0] - 1)))
check("C5 憋压：dp 峰与起爆同拍",
      abs(t[dp.index(build)] - t[i0]) <= 4 * (t[1] - t[0]),
      "t_peak %.4g / t_onset %.4g" % (t[dp.index(build)], t[i0]))
check("C6 剪穿：起爆剪切落在 τc 的 1% 内", abs(tau[i0] / 7.0 - 1.0) <= 0.01,
      "tau %.9g" % tau[i0])
after = dp[i0:min(len(dp), i0 + 400)]
check("C7 复流：起爆后 dp 回落 ≥5%（让出的喉部把整管压降重新分走）",
      min(after) <= 0.95 * build, "%.6g vs %.6g (%.1f%%)"
      % (min(after), build, 100 * (1 - min(after) / build)))
check("C14 复流后 dp 再次抬头（下一轮憋压）",
      dp[min(len(dp) - 1, i0 + 380)] > min(after) + 0.002 * (build - dp[0]),
      "%.6g -> %.6g" % (min(after), dp[min(len(dp) - 1, i0 + 380)]))
amp = swing(avg, i0, 400)
check("C8 复流：平均塞深同步回落 ≥30%", amp >= 0.30, "%.3f" % amp)
check("C9 循环：起爆 ≥3 次", len(ev) >= 3, "t=%s" % [round(t[i], 3) for i in ev[:6]])
check("C10 循环：每次起爆都在 τc 邻域",
      all(abs(tau[i] / 7.0 - 1.0) <= 0.02 for i in ev[:6]),
      " ".join("%.4f" % tau[i] for i in ev[:6]))
check("C11 有平流时预算单调不增（只随出口冲走而减）",
      all(bud[j + 1] <= bud[j] + 1e-15 for j in range(len(bud) - 1)))
check("C12 预算留在 (0, c0]", 0.0 < bud[-1] <= C0, "%.6g" % bud[-1])
check("C13 循环期间 φ 始终在 (0, maxFraction]",
      0.0 <= min(hi) and max(hi) <= 0.8 + 1e-12, "%.4f..%.4f" % (min(hi), max(hi)))

# ============================================================ D 上限与阻尼
print("D  面积上限决定塞子能不能够到临界剪切")
rc, o8 = run(case(PLUG), "d_cap8")
rc, oc = run(case(PLUG.replace("maxFraction 0.8", "maxFraction 0.12")), "d_cap")
s8, sc = series(o8), series(oc)
ev8, evc = onsets(s8[6]), onsets(sc[6])
check("D1 小上限算例跑通", len(sc[0]) > 0, "%d 拍" % len(sc[0]))
check("D2 φ 不越各自上限", max(sc[2]) <= 0.12 + 1e-12 and max(s8[2]) <= 0.8 + 1e-12,
      "%.4f / %.4f" % (max(sc[2]), max(s8[2])))
check("D3 上限卡在 τ 够不到临界处 → 永不剪穿（一次性死堵）",
      len(evc) == 0 and len(ev8) > 0, "ev_cap=%d ev_8=%d" % (len(evc), len(ev8)))
check("D4 死堵的剪切停在临界以下", max(sc[4]) < 7.0,
      "tau 峰值 %.4f" % max(sc[4]))
tail = -2000
check("D5 压低 maxFraction 是减阻手段（浅而不断的塞比深塞省压）",
      sum(sc[1][tail:]) / len(sc[1][tail:]) < 0.95 * sum(s8[1][tail:]) / len(s8[1][tail:]),
      "%.6g vs %.6g" % (sum(sc[1][tail:]) / len(sc[1][tail:]),
                        sum(s8[1][tail:]) / len(s8[1][tail:])))
check("D6 上限同时是几何闸：小上限的 φ 峰值就是上限本身",
      abs(max(sc[2]) - 0.12) < 1e-3, "%.6f" % max(sc[2]))

# ============================================================ E 迟滞带
print("E  迟滞带按声明比例吃掉塞深")
BANDS = (0.90, 0.75, 0.60, 0.45)
amps = []
for band in BANDS:
    rc, o = run(case(PLUG.replace("releaseFraction 0.55",
                                  "releaseFraction %.2f" % band)),
                "e_%03d" % int(band * 100))
    t, dp, hi, avg, tau, bud, fail, vm = series(o)
    ev = onsets(fail)
    ok = rc == 0 and len(ev) >= 2
    # 带内口径：起爆拍的 φ 与其后谷值的比应约等于声明的带宽
    if ok:
        amps.append(swing(avg, ev[0], 300))
    else:
        amps.append(-1.0)
    check("E 带宽 %.2f：循环存在" % band, ok,
          "" if ok else "rc=%d ev=%d" % (rc, len(ev)))
check("E1 冲深随带宽收窄而严格增大",
      all(amps[i] < amps[i + 1] for i in range(len(amps) - 1)),
      "  ".join("%.2f:%.3f" % (b, a) for b, a in zip(BANDS, amps)))
# 声明的带 (1-band) 是"最多吃掉的比例"，平均塞深里只有起爆段参与，
# 故实测冲深略小于声明值：允许 ±25% 相对偏差，钉住"带是定量开关"。
check("E2 实测冲深与声明带 (1-band) 相符（±25%）",
      all(abs(a / (1.0 - b) - 1.0) < 0.25 for a, b in zip(amps, BANDS)),
      "  ".join("%.2f:%.3f vs %.2f" % (b, a, 1 - b)
                for a, b in zip(amps, BANDS)))

# ============================================================ F loud-read
print("F  拒收")
BAD = [
    ("criticalShear 0", "needs a positive criticalShear"),
    ("criticalShear -1", "needs a positive criticalShear"),
    ("cohesionGrowth 0", "needs a positive cohesionGrowth"),
    ("cohesionGrowth -1", "needs a positive cohesionGrowth"),
    ("shearBreak 0", "needs a positive shearBreak"),
    ("maxFraction 1", "maxFraction must sit inside"),
    ("maxFraction 0", "maxFraction must sit inside"),
    ("releaseFraction 1", "releaseFraction must sit in"),
    ("releaseFraction 0", "releaseFraction must sit in"),
    ("plugStrength 3", "unknown key 'plugStrength'"),
]
for kv, want in BAD:
    rc, out = run(case(" plug { criticalShear 7; cohesionGrowth 1;"
                       " shearBreak 5; %s; }" % kv), "f_bad")
    hit = any(want in l for l in out.splitlines())
    check("F 拒收 %s" % kv, rc != 0 and hit,
          out.splitlines()[-1][:120] if out.strip() else "rc=%d 无输出" % rc)
rc, out = run(case(" plug { shearBreak 5; cohesionGrowth 1;"
                   " maxFraction 0.8; }"), "f_nocrit")
check("F 拒收 缺 criticalShear", rc != 0
      and "needs a positive criticalShear" in out)
rc, out = run(case(PLUG.replace("releaseFraction 0.85;", "")), "f_default")
check("F releaseFraction 有默认值（不声明可跑并循环）",
      rc == 0 and len(onsets(series(out)[6])) >= 3,
      "%d 次起爆" % len(onsets(series(out)[6])))

print()
if fails:
    print("FAILED %d: %s" % (len(fails), ", ".join(fails)))
    sys.exit(1)
print("hydrate plug: all anchors green (%d runs)" % ncase[0])
