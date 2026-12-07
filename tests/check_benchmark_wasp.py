#!/usr/bin/env python3
"""5.404 (P3-⑤): 第三方外部真值对算 —— Srichai (1994) WASP 环道 10 bar(g)
水平空气-水分层流，5 个逐 run 实测工况。

为什么是这一批数据。排查文档 §9 里 ⑤ 的硬约束是"必须可核实的公开数据、
不得编造发表数值"。检索过的候选与结论：OnePetro/SPE 原始论文（付费墙，
数值表无法核实）、SLB/OLGA 官方 verification（proprietary 字段数据）、
TUFFP 水合物论文与 arXiv 1701.00387（只有图没有表）、Zenodo/Dryad/Figshare
泛化检索（无对口数据集）。Srichai 的 Imperial College 博士论文在 CORE 上
全文开放，Figure 4.14 的图题**逐字**写出了每个 run 的 Ug / UL / 压力梯度 /
持液率四个量，Table 4.1 又给出同一批实验的实测物性，因此它是本次唯一能
"把数字一行行抄进仓库"的外部真值。转录与出处全部登记在
tests/benchmarks/wasp10bar.tsv，本 checker 只读那个文件，不在代码里另存一份数据。

内核侧的对照面是 chflow-1d-twofluid 的两相两流体模型：入口用
boundaries inlet { type phaseRates; vsl; vsg; } 直接给出论文测的两个表观速度，
出口定压；dp/dz 取 app 自己结算的整管压降除以管长，持液率取末轮 20 个 cell
的 alpha 均值（内核 alpha = 液相体积分数）。物性用论文原值，不重算 EOS。

分五组断言，前四组是"能不能算、算得对不对自己"，第五组才是"跟别人测的
东西差多少"：

  A  数据自检（转录保险）：单调性、持液率高于无滑移值、Re_sG 与相速度落在
     论文自述范围内、密度比落在论文包络内。抄错一个数字就会在这里炸。
  B  内核忠实度：内核不 fatal、末轮 vsl/vsg 与声明逐位一致、alpha 沿程均一
     （即真的收敛到稳态而不是边界残波）、dp 为正。
  C  初值无关性：三种截然不同的 initial alpha 必须给同一个 dp 与 alpha，
     排除"基准读数其实是 initial 的回声"这一致命解释。
  D  外部真值对算：分档。粗界面端（4.14e、4.14d）按文献带宽做真值通过线；
     平滑界面端与持液率登记为**已知差距**，断言其超出文献带宽（不许反向
     "碰巧通过"），并把 5 个读数钉成回归在册值。
  E  机制钉死：默认闭包在水平管上给出严格零滑移（alpha == λL），持液率
     因此必然偏低；改用 dynamic 闭包、界面阻力调小 100 倍，持液率仍在
     λL 附近 —— 登记这条是为了说明该差距不是调参能关掉的。

手工复算单点可用 tests/benchmarks/wasp10bar-414e.dict（与本 checker 生成的字典逐字同源）。

usage: check_benchmark_wasp.py <chflow-1d-twofluid> [wasp10bar.tsv]
"""
import os
import re
import subprocess
import sys
import tempfile

if len(sys.argv) < 2:
    raise SystemExit(__doc__)

EXE = os.path.abspath(sys.argv[1])
HERE = os.path.dirname(os.path.abspath(__file__))
TSV = os.path.abspath(sys.argv[2]) if len(sys.argv) > 2 else os.path.join(
    HERE, "benchmarks", "wasp10bar.tsv")

# 模型管长与网格：实测梯度是 2 m 量距上的局部量，水平管摩阻沿程均一，
# 故模型管长只需保证收敛；登记为 10 m × 20 段（收敛性见 C 组）。
MODEL_L = 10.0
MODEL_N = 20
MODEL_DT = 0.001
MODEL_END = 60.0

fails = []


def check(name, cond, detail=""):
    print(f"{'ok:  ' if cond else 'FAIL:'} {name} {detail}")
    if not cond:
        fails.append(name)


def rel(a, b):
    return abs(a - b) / max(abs(b), 1e-300)


def near(a, b, rtol):
    return rel(a, b) <= rtol


# ---------------------------------------------------------------- 数据读入
def load(path):
    """TSV: '#' 注释（其中 '# @key\\tvalue' 是元数据），数据表头一行，数值若干行。"""
    meta, rows = {}, []
    hdr = None
    for raw in open(path, encoding="utf-8").read().splitlines():
        line = raw.rstrip("\n")
        if line.startswith("#"):
            m = re.match(r"^#\s*@(\w+)\s+(.*)$", line)
            if m:
                meta[m.group(1)] = m.group(2).strip()
            continue
        if not line.strip():
            continue
        cols = line.split("\t")
        if hdr is None:
            hdr = cols
            continue
        rows.append(dict(zip(hdr, cols)))
    return meta, rows


meta, rows = load(TSV)
P = {k: float(v) for k, v in meta.items()}
RUNS = []
for r in rows:
    RUNS.append(dict(label=r["run"], ug=float(r["Ug"]), ul=float(r["UL"]),
                     dp=float(r["dpdz"]), hl=float(r["HL"])))
check("A0 数据文件解析（元数据 >=12 项、run 5 行）",
      len(RUNS) == 5 and len(meta) >= 12,
      f"meta={len(meta)} runs={len(RUNS)}")

D, ROUGH = P["D"], P["roughness"]
RHO_L, RHO_G = P["rhoL"], P["rhoG"]
MU_L, MU_G = P["muL"], P["muG"]
P_ABS, T_K = P["p_abs"], P["T"]


# ---------------------------------------------------------------- 内核求解
def case_text(ug, ul, closure, alpha0):
    return (
        "fluid { rhoL %.6g; rhoG %.6g; muL %.6g; muG %.6g; }\n"
        "pipes { line { length %.6g; diameter %.6g; roughness %.6g;"
        " angleDeg 0; sections %d; } }\n"
        "closure {\n    %s\n}\n"
        "initial { alpha %.6g; temperature %.6g; }\n"
        "boundaries { inlet { type phaseRates; vsl %.6g; vsg %.6g; }\n"
        "             outlet { type fixedPressure; p %.8g; } }\n"
        "time { dt %.6g; endTime %.6g; reportEvery %d; }\n"
        % (RHO_L, RHO_G, MU_L, MU_G, MODEL_L, D, ROUGH, MODEL_N,
           closure, alpha0, T_K, ul, ug, P_ABS,
           MODEL_DT, MODEL_END, int(MODEL_END / MODEL_DT)))


def solve(ug, ul, closure="model wallis;", alpha0=0.5):
    """跑内核，返回 (dp/dz, 持液率均值, 持液率沿程极差, 末轮 vsl, 末轮 vsg, err)。"""
    fd, path = tempfile.mkstemp(suffix=".dict")
    try:
        os.write(fd, case_text(ug, ul, closure, alpha0).encode())
        os.close(fd)
        out = subprocess.run([EXE, path], capture_output=True, text=True)
    finally:
        if os.path.exists(path):
            os.unlink(path)
    if out.returncode != 0:
        tail = (out.stdout + out.stderr).strip().splitlines()
        return None, None, None, None, None, (tail[-1] if tail else "no output")
    lines = out.stdout.splitlines()
    dp = [float(m.group(1)) for m in
          (re.search(r"vm [\d.eE+-]+ dp (-?[\d.eE+-]+)", l) for l in lines)
          if m]
    tail = [l for l in lines if " cell " in l][-MODEL_N:]
    hl = [float(m.group(1)) for m in
          re.finditer(r"alpha (-?[\d.eE+-]+)", "\n".join(tail))]
    vsl = [float(m.group(1)) for m in
           re.finditer(r" vsl (-?[\d.eE+-]+)", "\n".join(tail))]
    vsg = [float(m.group(1)) for m in
           re.finditer(r" vsg (-?[\d.eE+-]+)", "\n".join(tail))]
    if not dp or len(hl) < MODEL_N:
        return None, None, None, None, None, "report has no dp line or no cells"
    return (dp[-1] / MODEL_L, sum(hl) / len(hl), max(hl) - min(hl),
            vsl[-1], vsg[-1], None)


# ---------------------------------------------------------------- A 数据自检
print("\n=== A 数据自检（转录保险）===")
dps = [r["dp"] for r in RUNS]
hls = [r["hl"] for r in RUNS]
ugs = [r["ug"] for r in RUNS]
check("A1 实测压力梯度随 Ug 严格单调上升（论文 §4.3.3 结论）",
      all(b > a for a, b in zip(dps, dps[1:])), str(dps))
check("A2 实测持液率随 Ug 严格单调下降（论文 §4.3.1 结论）",
      all(b < a for a, b in zip(hls, hls[1:])), str(hls))
lams = [r["ul"] / (r["ul"] + r["ug"]) for r in RUNS]
check("A3 每个 run 的 HL 实测 > 无滑移液相分数 λL（分层流应有滑移）",
      all(r["hl"] > lam for r, lam in zip(RUNS, lams)),
      " ".join(f"{r['label']}:{r['hl']:.3f}>{lam:.4f}"
               for r, lam in zip(RUNS, lams)))
resg = [RHO_G * r["ug"] * D / MU_G for r in RUNS]
check("A4 Re_sG 全部落在论文自述区间 [%d, %d]"
      % (P["ReG_min"], P["ReG_max"]),
      all(P["ReG_min"] <= x <= P["ReG_max"] for x in resg),
      " ".join(f"{x:,.0f}" for x in resg))
check("A5 Ug / UL 全部落在 Table 4.1 的 10 bar(g) 区间",
      all(P["Ug_min"] <= r["ug"] <= P["Ug_max"] and
          P["UL_min"] <= r["ul"] <= P["UL_max"] for r in RUNS),
      " ".join(f"{r['ug']}/{r['ul']}" for r in RUNS))
check("A6 密度比 ρL/ρG 落在论文包络 [%d:1, %d:1]"
      % (P["densRatio_min"], P["densRatio_max"]),
      P["densRatio_min"] <= RHO_L / RHO_G <= P["densRatio_max"],
      f"= {RHO_L / RHO_G:.1f}:1")


# ---------------------------------------------------------------- B 内核忠实度
print("\n=== B 内核执行与边界忠实度（默认闭包 model wallis）===")
res = {}
for r in RUNS:
    g, h, spread, vsl, vsg, err = solve(r["ug"], r["ul"])
    if err:
        check(f"B0 {r['label']} 内核未 fatal", False, err)
        continue
    res[r["label"]] = (g, h, spread, vsl, vsg)
check("B0 5 个工况全部求解成功", len(res) == 5, f"成功 {len(res)}/5")
check("B1 末轮 vsl/vsg 与声明的表观速度逐位一致（phaseRates 被如实接收）",
      all(near(v[3], r["ul"], 1e-12) and near(v[4], r["ug"], 1e-12)
          for r, v in ((x, res[x["label"]]) for x in RUNS if x["label"] in res)))
check("B2 末轮持液率沿程均一（收敛到稳态，不是边界残波）",
      all(v[2] < 1e-9 for v in res.values()),
      "极差 " + " ".join(f"{k}:{v[2]:.2e}" for k, v in res.items()))
check("B3 dp/dz 全部为正", all(v[0] > 0 for v in res.values()))


# ---------------------------------------------------------------- C 初值无关性
print("\n=== C 初值无关性（防止把 initial 的回声当成模型答案）===")
anchor = RUNS[-1]
ic = [solve(anchor["ug"], anchor["ul"], alpha0=a0)
      for a0 in (0.02, 0.5, 0.9)]
ok_ic = all(c[5] is None for c in ic)
check("C0 三种 initial alpha 均求解成功", ok_ic)
if ok_ic:
    base = ic[0]
    check("C1 三种 initial alpha 给出同一 dp/dz（相对差 < 1e-9）",
          all(near(c[0], base[0], 1e-9) for c in ic),
          f"{anchor['label']} dp/dz = " +
          " ".join(f"{c[0]:.9f}" for c in ic))
    check("C2 三种 initial alpha 给出同一持液率（相对差 < 1e-9）",
          all(near(c[1], base[1], 1e-9) for c in ic),
          " ".join(f"{c[1]:.9f}" for c in ic))


# ---------------------------------------------------------------- D 外部真值
print("\n=== D 与外部实测值的对算台账 ===")
print(f"{'run':7s} {'Ug':>6s} {'UL':>6s} {'λL':>8s} "
      f"{'dp实测':>8s} {'dp算':>10s} {'err%':>7s} "
      f"{'HL实测':>7s} {'HL算':>10s} {'err%':>7s}")
# 5.404 在册回归值（本机 chflow-1d-twofluid 默认闭包，2026-12-07 取得）
REG_DP = {"4.14a": 37.814461, "4.14b": 46.039239, "4.14c": 77.480896,
          "4.14d": 91.176108, "4.14e": 149.875952}
REG_HL = {"4.14a": 0.0816326531, "4.14b": 0.0645161290,
          "4.14c": 0.0441441441, "4.14d": 0.0428142896,
          "4.14e": 0.0240137221}
errs_dp, errs_hl = {}, {}
for r, lam in zip(RUNS, lams):
    v = res.get(r["label"])
    if not v:
        continue
    ed, eh = 100 * (v[0] / r["dp"] - 1), 100 * (v[1] / r["hl"] - 1)
    errs_dp[r["label"]] = ed
    errs_hl[r["label"]] = eh
    print(f"{r['label']:7s} {r['ug']:6.3f} {r['ul']:6.3f} {lam:8.5f} "
          f"{r['dp']:8.1f} {v[0]:10.4f} {ed:+7.1f} "
          f"{r['hl']:7.3f} {v[1]:10.7f} {eh:+7.1f}")

seq = [res[r["label"]] for r in RUNS if r["label"] in res]
check("D1 模型 dp/dz 随 Ug 单调上升（与实测同向）",
      len(seq) == len(RUNS) and all(b[0] > a[0] for a, b in zip(seq, seq[1:])))
check("D2 模型持液率随 Ug 单调不升（与实测同向）",
      all(res[b["label"]][1] <= res[a["label"]][1] + 1e-12
          for a, b in zip(RUNS, RUNS[1:]) if a["label"] in res and b["label"] in res))

# 文献带宽：同一批数据上已发表关联式的 |平均偏差|+标准差，取五家最大值
# （Srichai 1994 Table 5.2/5.3/5.4/5.5/5.9，空气-水 @10 bar(g)，梯度列）
LIT_BAND_DP = max(15.37 + 22.79,      # Sinai (1983)   Table 5.2
                  31.77 + 6.21,       # Kowalski (1987) Table 5.3
                  6.41 + 9.72,        # Andritsos & Hanratty (1987) Table 5.4
                  20.05 + 9.34,       # Hand (1991)     Table 5.5
                  21.62 + 14.62)      # 论文自身方法     Table 5.9
check("D3 粗界面端 4.14e 的梯度误差落在文献关联式带宽内（|%.1f%%| <= %.1f%%）"
      % (errs_dp["4.14e"], LIT_BAND_DP),
      abs(errs_dp["4.14e"]) <= LIT_BAND_DP,
      f"文献带宽 ±{LIT_BAND_DP:.1f}%")
check("D4 次粗界面端 4.14d 的梯度误差同档（|%.1f%%| <= %.1f%%）"
      % (errs_dp["4.14d"], LIT_BAND_DP),
      abs(errs_dp["4.14d"]) <= LIT_BAND_DP)
check("D5 平滑界面端 4.14a 系统性**超出**文献带宽且偏高（已知差距 G-⑤-1，"
      "不许反向碰巧通过）",
      errs_dp["4.14a"] > LIT_BAND_DP,
      f"实测 +{errs_dp['4.14a']:.1f}% vs 带宽 ±{LIT_BAND_DP:.1f}%")
check("D6 梯度台账未漂移（5 个读数相对在册值 < 1%）",
      all(near(res[k][0], REG_DP[k], 0.01) for k in REG_DP if k in res),
      " ".join(f"{k}:{res[k][0]:.6f}" for k in REG_DP if k in res))
check("D7 持液率台账未漂移（5 个读数相对在册值 < 1%）",
      all(near(res[k][1], REG_HL[k], 0.01) for k in REG_HL if k in res))
LIT_BAND_HL = max(50.69 + 12.09, 2.56 + 9.40, 25.86 + 14.46,
                  7.93 + 5.36, 7.58 + 7.20)
check("D8 持液率全线**超出**文献带宽（同一差距 G-⑤-1 的第二条登记）",
      all(abs(e) > LIT_BAND_HL for e in errs_hl.values()),
      f"文献带宽 ±{LIT_BAND_HL:.1f}%，实测 " +
      " ".join(f"{k}:{e:+.1f}%" for k, e in errs_hl.items()))


# ---------------------------------------------------------------- E 机制
print("\n=== E 偏差归因（水平管上的滑移机制）===")
check("E1 默认闭包在水平管上给出严格零滑移：alpha == λL（相对差 < 1e-6）",
      all(near(res[k][1], lams[i], 1e-6)
          for i, r in enumerate(RUNS) for k in [r["label"]] if k in res),
      "这就是持液率必然偏低的机制根因")
dyn = {}
for r in RUNS[:3]:
    g, h, spread, vsl, vsg, err = solve(
        r["ug"], r["ul"], closure="model dynamic;\n    interfacialDrag 1000;")
    if not err:
        dyn[r["label"]] = (g, h)
check("E2 dynamic 闭包（interfacialDrag 1000）能出滑移但持液率仍在 λL 同量级",
      len(dyn) == 3 and
      all(0.8 * (r["ul"] / (r["ul"] + r["ug"])) < dyn[r["label"]][1]
          < 1.6 * (r["ul"] / (r["ul"] + r["ug"]))
          for r in RUNS[:3] if r["label"] in dyn),
      " ".join(f"{k}:{v[1]:.5f}" for k, v in dyn.items()))
weak = solve(RUNS[0]["ug"], RUNS[0]["ul"],
             closure="model dynamic;\n    interfacialDrag 100;")
check("E3 界面阻力降 10 倍后持液率仍达不到实测（差距不是调参能关掉的）",
      weak[5] is None and weak[1] < RUNS[0]["hl"],
      "" if weak[5] else f"alpha={weak[1]:.5f} < 实测 {RUNS[0]['hl']:.3f}")

print("\n" + ("FAILED: " + ", ".join(fails) if fails else
              f"external benchmark ledger ok ({len(RUNS)} runs, "
              f"Srichai 1994 WASP 10 bar(g))"))
sys.exit(1 if fails else 0)
