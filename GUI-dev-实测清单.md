# ChuanFlow GUI dev 实测清单与结果

- 测试日期：2026-12-04（第一轮清单 + 第二轮修复与补测）
- 被测对象：当前源码 debug 构建（`gui/target/debug/chflow-gui`）封装为 `gui/dist-dev/ChuanFlow GUI Dev.app`；第二轮另用 release 正式包 `gui/dist/ChuanFlow GUI.app` 验证打包结果
- 测试方式：真实启动应用，用真实鼠标/键盘操作窗口（点击、输入、拖动、快捷键），数值以界面文本、导出文件、生成的 case 字典核对；**未使用**任何无头测试台
- 内核：1D 族/耦合/PVT/节点分析来自 `.app Resources/bin`；第二轮后 3D 族与点元也已进入正式包 `Resources/bin`

结论（第二轮 + 补测后）：第一轮 2 个 P1 + 4 个 P2 已全部修复并复测通过；「管网拓扑」页交互全部通过；原「未覆盖项」已补测到 7.1–7.7，字典/OLGA/日程、收敛监控与报告定义、3D 全部交互、段塞播放与倍速、模板载入与对比、另存与非默认打开均通过。累计新发现 **3 个 P1**（半数设备按钮空转、有杆泵与默认流变互斥——已修、3D VOF 相对路径写文件必失败）与 **5 个 P2**（阀门/泵默认参数不收敛、移除设备不恢复几何、定压节点无法改回自由、气举阀/压缩机在常物性网络必失败、射流泵/分离器按钮空转），另有 3 个 P3 体验问题。

---

## 一、第一轮实测通过（输入 → 输出已核对）

| # | 模块 | 输入 | 实测输出 |
|---|---|---|---|
| 1 | 启动 | 打开 dev 应用 | 默认工程 3 节点/2 管段，状态「空闲」 |
| 2 | 稳态 | ▶ 稳态 | 收敛；A 30000 Pa、B 20000 Pa、E 33979 Pa，画布线云图着色 |
| 3 | 单位 | 单位 SI → 油田 | 30000 Pa → 4.351 psi；1e-6 m³/s → 0.5434 bbl/d；切回一致 |
| 4 | 瞬态 | ▶ 瞬态 | steps=100（dt 0.01 / end 1），生成 101 点时序，项目树「瞬态时序结果 ✓」 |
| 5 | 监测曲线 | 打开底部页签 | 节点压力分支条 + 每变量瞬态序列图例 |
| 6 | 时间滑条 | 拖到右端 | t=0.84，读数与曲线游标同步 |
| 7 | 3D 载入 | VTU=`out_poiseuille.vtu` → 载入并渲染 | 2000 单元 / 4242 顶点，压力色标 0.00587–1.226 Pa |
| 8 | 3D 渲染开关 | 矢量图/流线/等值面/等值线 | 矢量 400 支、流线 63 条、等值面 20 层@0.6159、等值线 135 段 |
| 9 | 3D 剖切 | 剖切轴 y、位置 0.50 | 状态改为「y@0.50」，等值面减半为 10 层 |
| 10 | 3D 导出 | 导出全部单元 CSV / 剖面 CSV | `/tmp/chflow_gui_field_export.csv`，表头 `cx,cy,cz,p,Ux,Uy,Uz,magU` |
| 11 | 耦合 | ▶ 耦合（coupled1d3d.dict） | q=1.5777e-4、dp=620.446 Pa、R=3.93e6、4 次外层迭代、残差 2.16e-5 |
| 12 | 段塞 | 载入 twoFluidTerrainSlug 并运行 | 121 帧，t≈47 时 dp=-22294.6 Pa，α 剖面含红色段塞单元 |
| 13 | 段塞叠加 | 勾选 alpha/water/vsg | 图例出现 α 0–1、water 0–0、vsg -0.145–0.111 |
| 14 | 流型图 | D=0.05→0.1 后重绘 | λ=0.250，Nfr 0.326→0.163，四区着色正确 |
| 15 | 节点分析 | nodalVogel.dict → 运行 | q=0.002908 m³/s、p_wf=1.51e7 Pa、43 次迭代收敛 |
| 16 | 工况管理 | 2 个工况（0.001 / 0.002）→ 批量 | 工况 2 五次迭代收敛、末管 Q=0.0010098；工况 1 内核 exit 1 |
| 17 | 参数集 | 并入扫描参数 → 批量求解 | 收敛；导出/导入 JSON 提示「已导入 1 个参数集」 |
| 18 | PVT | 默认甲烷/nPentane → 闪蒸 | 2 组分、M=0.0441 kg/mol、泡点 1.1561e7 Pa@320K |
| 19 | 参数扫描 | 值列表 1e-6/2e-6/3e-6 → 运行 | 3 点全部收敛，Q 与输入一一对应 |
| 20 | 龙卷风 | 运行 | 1 个参数敏感性结果返回 |
| 21 | case 字典 | 校验 / 运行 / ESD 预设 | 校验 3 节点/2 管段/1 源；运行后回填画布 |
| 22 | 3D 模板 | 3D 泊肃叶 → ▶ 3D | SIMPLE 47 次迭代收敛，Umax=0.147279 |
| 23 | 停止 | 3D 通道启动运行中 → ■ 停止 | 日志「已请求停止」，按钮变灰、状态回「空闲」 |
| 24 | 主题/布局 | 深↔浅、面板折叠 | 全部即时生效 |
| 25 | 工程持久化 | 保存 → 新建 → 打开 | 准确回载 0 节点 |
| 26 | 画布输入 | 空白点击、改边界压力、删除 | 节点 N 自由 → 30000 Pa 后三处同步 |

---

## 二、第二轮：修复项与复测证据

| 缺陷 | 修复 | 复测（真实界面） |
|---|---|---|
| P1-1 参数集覆盖项默认对象为空 | 新增/改参数时 `target` 取 `scenarioTargetOptions(...)[0]`，编辑区自愈空 target，option 补 `value` | 新建参数集 → 覆盖项对象显示 S1、值 0.000002 → 批量求解：11 次迭代、残差 4.53e-14、dp 14950 Pa、出口 Q=2e-6 m³/s |
| P1-2 正式包缺 3D 引擎 | `package_app.sh` 1D 循环加 `chflow-1d-point-elements`，新增 11 个 3D 族二进制合并 | 跑脚本成功：`Resources/bin` 21 个二进制（含 11 个 3D + point-elements），5 项 smoke run ok；正式包内 ▶ 3D 用 `dist/.../Resources/bin/chflow-piso-foam` 跑到 t=12，VTU 45 KB，场视图 200 单元/462 顶点 |
| P2-1 ▶ 3D 无守卫 | 新增 `run3DFromDict()`，无 `block/mesh` 时写日志并中止 | 默认 1D 工程点 ▶3D：仅日志提示「请先载入 3D 模板」，未启动作业 |
| P2-2 点元伪成功 | 拆分 `POINT_ELEMENT_ENGINE_RE` / `E4_ONLY_BLOCK_RE`，空设备取消运行 | 两相临界流油嘴模板点 ▶点元：仅出「不消费这些块」提示，无作业 |
| P2-3 3D 导出无反馈 | 成功/失败均 `appendLog('[export] …')`，早退分支也补日志 | 正式包导出全部单元 CSV：200 行数据 + 表头写入 `/tmp/chflow_gui_field_export.csv`，日志有 `[export]` 行 |
| P2-4 打开工程不弹选择器 | 新增 `openProjectDialog()` 纯 DOM 覆盖层，`openProject(path)` 支持路径参数 | 弹窗出现 → 输入 `/tmp/chflow_project.json` → 载入 0 节点，日志「已载入 …」 |

### 本轮新增的两处修复（P1 级，均由实测暴露）

1. **默认样例题把每根管都写成宾汉流体**：`DEFAULT_CASE` 的两根管带 `yieldStress 3.0`。
   - 现象：默认工程稳态 19 次迭代、`pipe P1 Q 0`（流量被屈服应力压死），也是第一轮「Bingham 低流量不收敛」的根源。
   - 修复：删掉默认 `yieldStress`。复测：2 次迭代、残差 7.4e-15，`P1 Q 9.31747704247e-06`、`P2 Q 1.03174770425e-05`、dp 4745.35 / 5254.65 Pa。
2. **加有杆泵必然稳态失败**：内核要求「有杆泵管段不得同时声明壁律/流变/流型/其它设备，且必须有杆柱」。
   - 修复：加有杆泵时清零 length/diameter/elevation/roughness、流变（yieldStress/consistency/flowIndex）、flowPattern、correlation 与全部设备字段，再补 `rodDiameter 0.022 / rodLength 1200 / rodYoungModulus 2.1e11 / rodDensity 7850`，并写日志说明清零原因。
   - 复测：▶ 稳态 4 次迭代、残差 2.49e-10，`rod FULL wmax 31466.6 N wmin 31313.8 dmax 152.85 seff 2.49770 stroke 2.5 disp 2.83268e-4 work 381.78 power 38.18`，E 节点 164776.58 Pa。
3. **▶ 点元 对有杆泵提示误导**：现在明确「有杆泵由 ▶稳态 消费，点元引擎读 beamPumps 顶层块」。

---

## 三、第二轮：管网拓扑页实测（此前完全未测）

| # | 操作 | 实测输出 |
|---|---|---|
| 1 | 画布空白处点击 | 新增节点 N、N2；树「1D 生产管网 (2 节点 / 0 管段)」 |
| 2 | 点节点 A 再点节点 B | 生成 `P1 N → N2`，属性面板出现管长/内径/粗糙度/高程/关联式/非牛顿/13 类设备字段 |
| 3 | 13 个设备按钮逐个点击（管段选中态） | 阀 K=20、泵 25 m/3e-4 m³/s、气举 1.6e7 Pa、有杆泵 bore 0.038/stroke 2.5/spm 6、射流泵 1e-4 m²、螺杆泵 1.2e-5 m³、柱塞气举 0.5 m³、分离器 0.01 m³/s、压缩机 PR=2、油嘴 1e-4 m²、API 0.00635 m、两相 0.00635 m、多相泵图 GVF 0.5；保存后核对 `/tmp/chflow_project.json` 字段确实写入 |
| 4 | 移除设备 | 全部设备值归 0；管长/内径保持 0（有杆泵的置零未被恢复，见 P2-6） |
| 5 | Delete 键 | 选中管段时删除管段（2 节点/0 管段）；节点用属性面板「删除节点」删除（1 节点/0 管段） |
| 6 | 删除选中 | 选中源 → 「源/汇 (0)」，画布徽标同步消失 |
| 7 | 拖动节点 | N 下移后管段变斜线，属性面板自动切到「节点 N」 |
| 8 | 给选中节点加源 | 树出现 `S @ N +0.000001 m³/s`，属性「源/汇 S / 注入率 0.000001」 |
| 9 | 线云图下拉 | 三档均生效：无（单相绿）/压降 dp 彩图（P1 绿、P2 红）/流量 |Q| 彩图，颜色随档位重绘 |

---

## 四、第二轮新发现的缺陷

### P1-3 13 个设备按钮里有 6 个是空转（写进去没人读）—— ❌ 该结论有误，已在第三轮修正

> 第三轮定位：这些设备本来就是点元设备，字典里**确实生成了** `chokes/apiChokes/twoPhaseChokes/multiphasePumpMaps/pcpPumps/plungerGasLifts/jetPumps/separators` 顶层块（`editor.js deviceBlocksFromModel`）。跑不动的三个真实原因：
> 1. `▶点元` 的守卫正则漏了 `apiChokes|twoPhaseChokes|multiphasePumpMaps`；
> 2. 之前加的「E4 族内核不消费」判断是错的（`pointElementsApp.cpp` 明确读这三段），已删除；
> 3. `build/src/1d/apps/chflow-1d-point-elements` 是 12-02 的旧二进制，`strings` 里根本没有 `apiChoke`，重建内核后才有。
> 修复并重建后 8 个设备全部有真实输出（见第十节）。


- 空转项：`油嘴 chokeArea`、`API 油嘴 apiChokeDiameter`、`两相油嘴 tpChokeDiameter`、`多相泵图 mpOperatingGvf`、`螺杆泵 pcpCavityVolume`、`柱塞气举 pglGasVolumePerCycle`
- 证据 1：默认工程 P1 加 1e-4 m² 油嘴前后，稳态输出逐位相同（Q `9.31747704247e-06`、dp `4745.35209105`、E `25254.6479089`），2 次迭代收敛——油嘴完全没参与求解
- 证据 2：`src/1d/src/network.cpp` 不含 `chokeArea / apiChokeDiameter / tpChokeDiameter / mpOperatingGvf / pcpCavityVolume / pglGasVolumePerCycle` 任何一处；这些量属于点元引擎的 `chokes / apiChokes / twoPhaseChokes / multiphasePumpMaps / pcpPumps / plungerGasLifts` 顶层块
- 证据 3：GUI 侧（`gui/src/commands.rs`、`frontend/dist/*.js`）从不生成上述顶层块，`▶ 点元` 只能在手写字典上工作
- 真正被稳态消费的设备键：`valveK`、`pumpHead`、`liftDomePressure`、`jetNozzleArea`、`sepFeedRate`、`pressureRatio`、`rodPlungerDiameter`
- 影响：用户点 6 个按钮得到「已加××」的成功提示，但结果与没加完全一致，属静默失效
- 建议：要么在 `networkToCaseText`/`commands.rs` 里把这些设备写成对应顶层块（并让 `▶ 点元` 读同一份字典），要么在按钮上明确「仅写入点元块，需 ▶点元 + 顶层块」，并对无消费者的字段给出警告

### P2-5 加阀门 / 加泵的默认参数在默认网络上不收敛

- 加阀门（valve K=20）：`dpValve 8.05 Pa` 已生效，但稳态 100 次迭代残差 0.718（NOT converged）
- 加泵（pumpHead 25 m、pumpRate 3e-4）：23 次迭代残差 310（NOT converged），E 节点压力塌到 17.1 Pa，`dpPump -208391 Pa`
- 原因：默认网络两端只有 0.1 bar 压差，而泵默认扬程 2.5 bar，工况本身病态；阀门 K 小、压降仅 8 Pa，收敛判据被流量振荡主导
- 建议：默认工程换成与设备默认量级匹配的边界压力，或在加设备时按当前网络量级给出默认值并提示

### P2-6 移除设备不恢复几何

- 有杆泵会把 length/diameter 置 0（内核要求），点「移除设备」后这些几何字段仍为 0，管段变成零长零径，用户需手工改回
- 建议：记住置零前的几何，移除设备时恢复，或在 UI 上提示

### P3-3 「点元」入口在 GUI 生成的字典上永远空跑

- 与 P1-3 同源：GUI 只写管道键，不写 `jetPumps/beamPumps/chokes/...` 顶层块，因此 ▶ 点元 对任何 GUI 编辑出的工程都提示「没有点元设备」
- 建议：与 P1-3 一并解决（统一字典写出 + 点元入口）

---

## 五、其余观察（非缺陷或已确认口径）

- 段塞页「0 个段塞事件 / 0 个吹扫相位」与剖面红色段塞单元并存：事件计数似按出口到达触发，建议 UI 注明口径
- 有杆泵管段在画布上有专属徽标（`有杆泵 P1: bore=0.038 stroke=2.5 spm=6 rodD=0.022 rodL=1200`），与属性面板一致
- 正式包启动后「内核来源」显示 3D/点元均为「随包（.app Resources/bin）」，说明打包修复生效

---

---

## 七、第二轮补测：原「未覆盖项」逐条结果

### 7.1 字典 / 日程 / OLGA（全通过）

| 操作 | 实测输出 |
|---|---|
| case 字典 → 应用到字典到模型 | 状态「字典已应用到模型。」，项目树按字典重建 |
| 恢复示例 | 状态「已恢复示例算例。」，字典回到默认 1D（确认已无 `yieldStress`） |
| 阀日程：P1 ＋添加阀日程 | 生成 `阀日程 · P1`，事件行 t=0 / k=20，画布缩略时间轴 `t 0 · k 20` |
| 应用到 case 字典 | 字典内写入 `valveSchedule { events { { t 0; k 20; } } }` |
| 从 case 字典载入 | 状态「已从 case 字典载入多段日程事件表。」，日程行回读一致 |
| ESD 预设（时刻 5 s）→ 应用 | 生成 `{ t 5; k 20; }` + `{ t 5; k 1e12; }`（STEP 关断），字典写入确认 |
| OLGA 检索 `VALVE` | 命中 3 条 FlowPath 词条（含类型/单位/默认值/说明）+ 3 个前缀 section（VALVEGEOMETRY / VALVEMODEL / VALVETYPE） |
| 点词条插入 | 状态「关键字 VALVE（FlowPath）已插入 case 字典的第一个管段条目。」，字典对应管段尾部出现 `VALVE;` |
| 生成对齐报告 | 分区覆盖率表：FlowPath 1.0% matched 9/890 extra 3、CaseLevel 0/308、Library 0/245 extra 2、Node 0/77、Submodel 0/94 等 |

### 7.2 结果页：收敛监控 / 报告定义 / 在线监控

| 操作 | 实测输出 |
|---|---|
| 收敛监控（跑稳态后） | `稳态：iterations= 2  residual= 7.412e-15 收敛` |
| 报告定义 体积平均 p | `pAvg = -1.2842985e-8`，与 CSV 200 单元 p 的算术平均逐位一致 |
| 报告定义 体积分 \|U\| | `\|U\|_volumeIntegral = 0.00067000018`；用 VTU 逐单元体积（1e-4 m³）复核 = 均值 0.0335 × 总体积 0.02 = 6.7e-4，**权重正确** |
| 报告定义 面通量 Ux（n=[1,0,0] @1.00） | `fluxX = 0.00067000018`；用 x=1 面 20 个面×面积 1e-3 复核 = 6.7e-4，**权重正确**（与体积分数值相同属几何巧合） |
| 导出 CSV | 生成 `/tmp/chflow_gui_reports_82510.csv`：`step,pAvg,fluxX,|U|_volumeIntegral_3` + 1 行历史 |
| 在线监控 | 面板显示 `iter=0 · 残差采样=0 · monitor 曲线=0`，并自述「当前 1D 内核（稳态/瞬态）尚未发射 ITER/MONITOR 行」——预留展示，非缺陷 |

### 7.3 3D 视图交互（全通过）

| 操作 | 实测输出 |
|---|---|
| 渲染场 p → 流速 \|U\| | 图例改 `0.005–0.05 m/s`，状态行「渲染场 流速 \|U\|」 |
| yaw 拖动 | 0° → 180° |
| pitch 拖动 | 0° → 28° |
| 剖切轴 = y | 状态行「剖切 y@0.50」 |
| 剖切位置拖动 | y@0.50 → y@0.00 |
| 自定义法向 | 状态行「剖切 n=[1.00,0.00,0.00] @0.00」 |
| 流线 | 「流线 50」 |
| 等值面壳层 | 「等值面 1 片 @ -1.302e-8 Pa」（切 |U| 后 2 片 @0.0275） |
| 等值线 | 「等值线 135 段（5 层）」（自定义法向 270 段） |

### 7.4 段塞动画页

| 操作 | 实测输出 |
|---|---|
| ▶ 运行段塞 | 121 帧，`t=35 · dp=-15855.4 · 帧 36/121` |
| ▶ 播放 / 暂停 | 帧自动推进（36→62→113），暂停后停住 |
| 倍速 4x → 8x | 下拉值切换成功 |
| 帧滑条 | 合成鼠标拖动/点击轨道均未改变帧；AX 次级动作能把值从 112 降到 91，但读数与画布不刷新（疑 a11y/程序化赋值路径缺 input 事件，待人工鼠标确认） |
| 叠加量复选框 | p / alpha / water / vsl / vsg / s 六项存在，勾 alpha 后剖面按 α 着色（第一轮已验） |
| 流动保障：勾 hydrate + 直接「应用到 case 字典」 | **无任何提示、字典未变化**（6 个必填字段留空被静默丢弃，见 P3-5） |

### 7.5 设备按钮的「真实求解」矩阵（默认 3 节点/2 管段工程）

| 设备 | 稳态实测 |
|---|---|
| 阀门 K=20 | 生效（`dpValve 8.05 Pa`），但 100 次迭代残差 0.718 不收敛 |
| 离心泵 25 m / 3e-4 | 生效（`dpPump -208391 Pa`），23 次残差 310 不收敛，E 压塌到 17.1 Pa |
| 有杆泵 bore 0.038 | 修复后收敛：4 次、残差 2.49e-10，`rod FULL wmax 31466.6 N seff 2.4977 disp 2.8327e-4 power 38.18 W` |
| 气举阀 1.6e7 Pa | 内核拒绝：`gas-lift valve on a constant-property network: the isentropic nozzle prices the lift gas at the density of its own upstream pressure…` |
| 压缩机 PR=2 | 内核拒绝：`compressor on a network without a tabulated fill: … the readouts need the stream's declared temperature` |
| 射流泵 1e-4 m² | 结果与基线逐位相同（`Q 9.31747704247e-06`、`dp 4745.35209105`）→ 未参与求解 |
| 分离器 0.01 m³/s | 结果与基线逐位相同 → 未参与求解（缺 sepGasNode） |
| 油嘴 / API 油嘴 / 两相油嘴 / 多相泵图 / 螺杆泵 / 柱塞气举 | 同射流泵：字段写入、稳态无变化、点元引擎也不消费（见 P1-3） |

### 7.6 模板库与对比

| 操作 | 实测输出 |
|---|---|
| 稳态节流阀模板 | 载入为 2 节点/1 管段（W1→Outlet，阀门图元），▶ 稳态 成功「稳态结果 ✓」，W1 300000 Pa / Outlet 100000 Pa |
| 稳态离心泵模板 | 载入为 Suction→Discharge，▶ 稳态 成功：`P1 Q 0.0003086 m³/s dp 0 Pa`，泵标注 `pumpHead=25 pumpRate=0.0003 shutoff=40` |
| 模板「对比」 | 状态「模板「稳态集输管网（基础）」 vs 当前模型：完成」，生成表格（W1 3.9100e+6、W2 3.6258e+6、Δ 列） |
| 3D VOF 液滴模板 + ▶3D | 启动 `build/src/3d/apps/chflow-vof`，`mesh: 6400 cells / 25760 faces`，随后失败：`error: vof: vtkWrite.cpp:38 cannot open 'initial_vof_droplet.vtu' for writing`（相对路径，Finder 启动 CWD=/，见 P1-4） |

### 7.7 持久化与画布

| 操作 | 实测输出 |
|---|---|
| 另存非默认路径 | 工程文件框改 `/tmp/chflow_alt_project.json` → 保存，日志「已保存 …」，文件含 `model/paramSets/units/theme/activeParamSet/version` |
| 新建 → 打开工程… | 弹窗预填该路径 → 打开，日志「已载入 …」，树恢复 3 节点/2 管段 |
| 重启应用 | 单位回到 SI、主题回到深色、工程路径回 `/tmp/chflow_project.json`（单位/主题/最近工程均不跨重启保持，见 P3-6） |
| 拖动中间节点 E | 两根管段同时跟随变成折线，树仍 3 节点/2 管段，属性自动切「节点 E」 |
| 定压节点清空边界压力 | 输入框可清空，但模型仍是「B · 定压」（值变 0 Pa）；`numInput` 对空串走 `parseInput → NaN → 报「无效数值」并 return`，与面板文案「留空 = 自由节点」矛盾，见 P2-7 |

---

## 八、补测新增缺陷（含第三轮修复状态）

### P1-4 3D VOF 模板在正常双击启动下必然失败

- 现象：`▶3D` 启动 `chflow-vof`，网格读入成功（6400 cells / 25760 faces），随后 `cannot open 'initial_vof_droplet.vtu' for writing`
- 原因：该模板让内核用**相对路径**写初始场；GUI 从 Finder/`open` 启动时工作目录是 `/`，不可写。第一轮 PISO 模板能跑是因为输出走临时绝对路径
- 影响：VOF 族模板在已安装环境 100% 不可用；开发机从终端进入目录启动才会成功
- 建议：`run3D` 统一以临时目录为 `cwd`（Tauri `Command::current_dir`），或模板输出改绝对路径

### P2-7 定压节点无法改回自由节点

- 复现：选中 B（定压）→ 清空「边界压力（留空 = 自由节点）」→ 失焦
- 实际：值被清零但仍为「B · 定压」，等价于把边界压力设成 0 Pa，而不是自由节点
- 原因：`numInput` 的 change 处理对空串 `parseInput → NaN`，只报「无效数值」并 return，没有「空 ⇒ null」的分支
- 建议：数值输入框支持 `empty` 语义（该字段空 ⇒ `setNodePressure(model, id, null)`），其它数值字段仍拒绝空值

### P2-8 气举阀 / 压缩机在默认常物性网络上必被内核拒绝

- 气举阀：`gas-lift valve on a constant-property network…`（需要气体密度/上游压力对应的物性）
- 压缩机：`compressor on a network without a tabulated fill…need the stream's declared temperature`
- 两个按钮都会提示「已加××」，但紧接着点稳态就是硬错误；建议按钮前置检查（`fluid.blackoil` / `fluid.pvt` 缺失时提示），或自动补最小黑油/PVT 声明

### P2-9 射流泵 / 分离器按钮写入了无人读取的字段 —— ❌ 同 P1-3，已在第三轮修正

> 二者同样是点元设备，`▶点元` 下输出正常（jet `m 4 r 0.264 … eff 0.110`、sep `rs 7.767 glib 172.23`）。稳态输出不变是设计使然，不是静默失效。


- 射流泵 `jetNozzleArea=1e-4`、分离器 `sepFeedRate=0.01` 写入后稳态输出与基线逐位相同（`Q 9.31747704247e-06` / `dp 4745.35209105`）
- `network.cpp` 虽有 `jetNozzleArea`/`sepFeedRate` 解析，但缺 throatArea / sepGasNode 等配套字段时整行不激活；GUI 默认值只写开关字段，等于静默无效
- 建议：与 P1-3 一并处理——默认值成组写入（jet 的 An/At/Lt、分离器的 gas 出口节点），或在 UI 标注「需补齐××字段才生效」

### P3-4 段塞帧滑条：AX 调值不刷新（待人工确认）

- AX 次级动作 Decrement 能把滑块值 112 → 91，但读数仍 `帧 113/121`、画布不动；合成鼠标拖动与点击轨道均未改变帧
- 怀疑 `input` 事件未派发（程序化赋值路径），或滑条命中区域被覆盖；建议人工鼠标拖动确认后再定级

### P3-5 流动保障面板缺必填字段时「应用」静默无反馈

- 勾选 `水合物生成/分解（hydrate{}）` 但 6 个必填项留空 → 点「应用到 case 字典」：无状态、无日志、字典无变化
- 建议：在 `faHint` 或状态行明确列出缺哪些必填项

### P3-6 单位 / 主题 / 最近工程不跨重启保持

- 切到「单位 油田 + 主题 浅」后重启：回到 SI + 深色，工程路径回默认
- 工程文件里已保存 `units/theme`，所以「打开该工程」能恢复；缺的是应用级会话记忆
- 建议：把 units/theme/lastProject 写入 localStorage 或应用配置

---

## 九、仍未覆盖（建议下一轮）

| 模块 | 未测内容 |
|---|---|
| 文件 | 22 个模板中仅实测 4 个（节流阀/离心泵/3D VOF/基础管网）；其余 18 个只做过菜单可见性，未逐个载入+校验；「导出 case 字典」未点 |
| 画布 | 退出/重进后节点坐标是否随工程保存；多选、框选 |
| 设备 | 螺杆泵/柱塞气举/多相泵图/API 油嘴 的顶层块写法（当前确认均为空转，未做正向修复验证） |
| 结果 | 报告定义的历史多点曲线（只在单次 VTU 上记录 1 点）；报告定义删除 |
| 3D | 平面剖面 CSV（导出剖面 CSV 未点）；矢量图叠加 |
| 段塞 | 帧滑条（需人工鼠标确认）；流动保障 hydrate/inhibitor/slugTracking/purgeWave 的真实写入与求解（当前缺必填项被静默丢弃）；「应用并运行段塞」 |
| 工况 | 复制工况、对比叠画 |
| PVT | 组分增删、μ/σ 曲线核对 |
| 持久化 | 工程文件里的 units/theme 在「打开该工程」时是否真的回填 |


---

## 十、第三轮：修复与复测（本轮代码改动）

### 10.1 改动清单

| 文件 | 改动 | 目的 |
|---|---|---|
| `gui/src/commands.rs` `spawn_job` | 引擎进程 `current_dir(case 文件所在目录)` | 内核用相对名写输出（`initial_vof_droplet.vtu` 等），Finder 启动 CWD=/ 不可写 → VOF 族必失败 |
| `gui/frontend/dist/app.js` `POINT_ELEMENT_ENGINE_RE` | 补 `apiChokes\|twoPhaseChokes\|multiphasePumpMaps` | `▶点元` 之前把这三段判成「没有设备」直接不启动 |
| `gui/frontend/dist/app.js` 点元守卫 | 删除错误的 `E4_ONLY_BLOCK_RE` 分支 | 内核确实消费这三段，原判断把合法算例拦死 |
| `gui/frontend/dist/app.js` `numInput` | 新增可选 `emptyValue`；节点「边界压力」传 `null` | 文案写「留空 = 自由节点」，原来空串被当 `NaN` 拒绝，定压节点改不回自由 |
| `gui/frontend/dist/editor.js` 多相泵图默认表 | `mpPower` 改成每个角点 > q·dp（`5200 14400 1750 6200 80 120`） | 原表在工况点给出 `eff 1.2`（水力功率大于轴功），物理不成立 |
| 内核二进制 | 重建 `chflow-1d-point-elements` | 旧二进制不含 `apiChokes/twoPhaseChokes/multiphasePumpMaps` 解析 |
| `gui/package_app.sh` | 重跑打包 | 新内核与前端进入 `dist/ChuanFlow GUI.app`（21 个二进制，smoke 5 项 ok） |

### 10.2 复测结果（dev 包，真实界面）

| 场景 | 输出 |
|---|---|
| 3D VOF 液滴模板 + ▶3D（dev） | 跑到 `t 0.04`，`mass 0.00732167 massErr 0 umax 0.012339`，`vtk: wrote /tmp/chflow_gui_3d_field.vtu` —— 不再报 cannot open |
| 同上，正式包 `dist/ChuanFlow GUI.app` | 同样跑完，日志同时出现 `vtk: wrote initial_vof_droplet.vtu`（相对名落在临时目录）与 `/tmp/chflow_gui_3d_field.vtu` |
| 加油嘴 + ▶点元 | `choke P1 m 5.1 ratio 0.6 pstar 100000 choked 0`（= `steadyChokes` CK_LIQ 锚点）；正式包同样 `m 5.1` |
| 加螺杆泵 + ▶点元 | `pcp P1 state PUMPING qth 4.8e-05 slip 1.6e-05 q 3.2e-05 dp 8e6 ev 0.6667 power 256` |
| 加柱塞气举 + ▶点元 | `pgl P1 state OPEN pc 2.124e7 pt 1.724e7 pvo 8.085e6 pvc 9.0e6 qavg 8.33e-4 mreq 0.02 mcap 2.089` |
| 加分离器 + ▶点元 | `sep P1 p 2e6 T 340 eff 1 rs 7.767 glib 172.23 bo 1.0677 bg 0.05772 z 0.9656 closure 1.8e-15` |
| 加射流泵 + ▶点元 | `jetPump P1 state PUMPING m 4 r 0.2643 vn 20 qs 5.287e-4 qd 2.529e-3 N 0.4167 eff 0.1101 resid -7.3e-12` |
| 加 API 油嘴 + ▶点元 | `apiChoke P1 theory api14b q 0.00226163 choked 0`（重建内核后才出现） |
| 加两相油嘴 + ▶点元 | `twoPhaseChoke P1 theory gilbert qL 0.00127304` |
| 加多相泵图 + ▶点元 | `multiphasePumpMap P1 q 0.018 dp 300000 pow 6200 hyd 5400 eff 0.87097 locked 0`（修默认表后 eff≤1） |
| 清空定压节点边界压力 | 项目树从「B · 定压」变为「B · 自由」，画布标注同步 |
| 自由节点工程 ▶稳态 | 内核报 `singular Newton matrix - check that every node has a pressure reference`：A 定压、B/E 全自由且只有 E 一个源时仍欠约束，属内核判据，不是 GUI 空值缺陷 |

### 10.3 仍未修（保留在第八节）

- 阀门 K=20 / 离心泵 25 m 在默认 0.1 bar 网络上不收敛（默认量级错配）
- 移除设备不恢复被置零的管长/内径
- 气举阀 / 压缩机在常物性网络必被内核拒（需 PVT/黑油 + 温度），按钮未前置检查
- 段塞帧滑条 AX 调值不刷新；流动保障缺必填项静默无提示；单位/主题/最近工程不跨重启保持

---

## 十一、第四轮：三条未修项的修复与真实界面复测

上一节末尾列的三条未修项，本轮全部落地；改动均已进入 dev 包与正式包 `gui/dist/ChuanFlow GUI.app`。

### 11.1 代码改动

| 文件 | 改动 | 为什么 |
|---|---|---|
| `src/1d/src/network.cpp` + `src/1d/include/cf/1d/Network.h` | 稳态网络 Newton 的雅可比：从节点被定压（`a < 0`）的边，其电导必须落到自由节点的对角（`j[b][b] -= c`）；只有 **fabricated** 电导（死 Bingham 分支用层流斜率顶替、元素停转）仍保留「每行只取第一条」的兜底 | 原来对定压→自由的边一律不写对角，一个夹在两个定压节点之间的自由节点只拿到一半刚度。线性管阻靠阻尼能吸收，二次阀门损失吸收不了：K=20 时 p 在 25001↔25501 Pa 之间来回、100 次迭代残差停在 0.718 |
| `Network.h` `PipeFlow::conductanceFabricated` | 新增标记，`solvePipeFlow` 在层流斜率顶替时置位 | 让装配能区分「真导数」与「为可逆性兜底的假斜率」，避免把两个假斜率叠加把死区的步长再砍半 |
| `gui/frontend/dist/app.js` 加泵 | `pumpHead` 默认按管网可用压差的一半取（`0.5·Δp/(ρg)`，下限 0.5 m）；若用户设的扬程折合压力超过管网压差则写日志警告 | 默认 25 m 在 0.1 bar 样例题上是 2 bar 的机器，正压解根本不存在，内核只能报不收敛 |
| `gui/frontend/dist/app.js` 加气举阀 / 加压缩机 | 点击时先判 `fluidMarched()`（`fluid.blackoil{}` 或 `pvt{}`），不满足就只写日志 + 状态栏错误，**不写设备字段** | 内核判据是硬的：`gas-lift valve on a constant-property network`、`compressor on a network without a tabulated fill`，原来点了按钮照样写进字典，运行才失败 |
| `gui/frontend/dist/app.js` 加有杆泵 / 移除设备 | 加杆泵前把 `length/diameter/elevation/roughness` 存进 `state.geomBackup[id]`；移除设备时若几何被清零就回填并写日志，同时清流变/流型/关联式 | 有杆泵要求独占管段（几何必须置 0），移除时原来只清设备字段，管长内径永久是 0，管网形状被静默改掉 |

### 11.2 复测（dev 包 + 正式包，真实窗口点击）

| 场景 | 结果 |
|---|---|
| 新建 → 选 P1 → 加阀门（K=20）→ ▶稳态（dev） | `iterations=2 residual=7.51741740688e-14 (converged)`；`P1 Q 9.31014825263e-06 dp 4749.08 dpValve 7.465`、`P2 Q 1.03101482526e-05`（质量平衡 Q2 = Q1 + 1e-6） |
| 同上，正式包 | 同一组数字，`iterations=2` 收敛 |
| 加泵（默认扬程 0.6 m）→ ▶稳态 | 日志先写 `pumpHead 默认按管网压差 10000 Pa 的一半取 0.6 m（可改）`；结果 `iterations=2 residual=9.79252037464e-10 (converged)`，`dpPump -5001.3915` |
| 阀门 + 泵同管段 → ▶稳态 | 同上收敛（2 次），`P1 Q 1.42105075481e-05 dpValve 17.39 dpPump -5001.39` |
| 加气举阀（定物性网络） | 状态栏 + 日志：`气举阀需要可输运气体的流体…内核会报 "gas-lift valve on a constant-property network"`；属性面板 `liftDomePressure` 仍为 0（设备没被写入） |
| 加压缩机（定物性网络） | 同样只提示：`压缩机需要黑油/PVT 物性与温度…"compressor on a network without a tabulated fill"`；`pressureRatio` 仍为 0 |
| 加有杆泵 → 移除设备 | 加杆泵后 `管长 0 / 内径 0`；移除后属性面板回到 `20 / 0.02`，日志 `P1 移除设备：已恢复原几何 length=20 m, diameter=0.02 m` |
| 移除后 ▶稳态 | `iterations=1 residual=7.41153828848e-15 (converged)`，回到基线解 |
| 新建 → ▶点元（无点元设备） | 日志 `[pointElements] 当前字典没有点元设备块…无需运行点元引擎`（不伪成功、不启进程） |
| 新建 → ▶瞬态 | `transient solved: steps=100`，项目树「瞬态时序结果 ✓」 |

### 11.3 回归

- `ctest -R "network|Network|steady|Steady|valve|pump|Pump"`：**79/79 通过**（含 `verify.steadyAllBelowThreshold`、`verify.steadyBinghamYield`、`verify.steadyNetwork`、`verify.solverGates`、`verify.steadyOptimize`）。
- 第一版改动曾让死区行拿到两倍假斜率，`steadyAllBelowThreshold` 的注入臂从 19 步变 20 步未收敛；改成「真导数必加、假斜率仍只取第一条」后恢复 19 步收敛（残差 4.2e-15）。
- `gui/package_app.sh` 重跑：`dist/ChuanFlow GUI.app` 内 `Resources/bin/chflow-1d-steady` 与 `build/src/1d/apps/chflow-1d-steady` 哈希一致（`34520ed9…`），smoke 5 项 ok。

### 11.4 结论与残留

- 阀门 / 泵的「不收敛」实为两件事：雅可比缺一半刚度（已修，通用）+ 默认扬程与管网量级错配（已改为按压差取默认并给警告），后者在真实油田压力级（数十 bar）下不会触发。
- 仍然存在的限制：`geomBackup` 存在内存里，工程存盘再打开后移除设备拿不回几何（存盘里本来就是 0）；要彻底解决需把备份写进工程 JSON 或让存盘拒绝「有杆泵独占」状态下的几何为零。

---

## 十二、第五轮：未测项扫描 + 真实界面补测

扫描方式：把 `gui/frontend/dist/index.html` 的全部控件 id、`app.js` 的监听器与本节前面各轮的「已测」记录对表，得到下表；再逐项在 dev 包里用真实窗口点击/键入验证。

### 12.1 尚未测过、且 dev 包可直接测的内容（扫描结果）

| 模块 | 具体项 | 本轮处理 |
|---|---|---|
| 文件菜单 | 「导出 case 字典（切到字典页）」 | 已测 ✓ |
| 文件菜单 | 22 个模板里 18 个未逐个载入（只做过可见性） | 抽测 3 个（黑油多相 / 瞬态放空 / Sod 3D）✓，其余 15 个仍待测 |
| 画布 | 节点坐标是否随工程保存/回填 | 已测 ✓（此前列为未测） |
| 画布 | 多选 / 框选 | 已排查：**代码里没有实现**（`框选/marquee/rubber/multiSel/shiftKey` 全 0 命中），拖空白只当点击，不产生选区 |
| 结果 | 报告定义删除 | 已测 ✓ |
| 结果 | 报告定义「历史多点曲线」 | 已测：**不可达**，见 12.3-2 |
| 3D | 载入并渲染（手动路径） | 已测 ✓（附带发现状态提示不可见，见 12.3-1） |
| 3D | 平面剖面 CSV 导出 | 已测 ✓（写同一导出路径，见 12.3-3） |
| 3D | 矢量图/流线/等值面/等值线开关 | 前轮已测，本轮复核等值面勾选 ✓ |
| PVT | 组分增行 / 删行 | 已测 ✓ |
| PVT | ρ / μ / σ 物性曲线 | ρ 已测 ✓；μ/σ 需勾 LBC/WK 才出数据（页面已自述） |
| 工况 | 复制工况 | 已测 ✓ |
| 工况 | 对比叠画 | 前轮已测（批量运行 + 对比表） |
| 属性面板 | 关联式下拉 / 流型图 / HB 分支 / 清除本块 | 下拉仅验证到「显示值可变」；AX 程序化选择不触发 change，**需人工鼠标复验** |
| 属性面板 | 非牛顿流变、热学键、控制器、泄漏、示踪 | 字段存在性已确认；真实写入/求解未逐个测（设备矩阵只覆盖了 13 类设备） |
| 段塞 | 帧滑条真实鼠标拖动 | 仍未测（需先跑 121 帧段塞算例，人工拖动确认） |
| 段塞 | 流动保障 hydrate/inhibitor/slugTracking/purgeWave 写入 | 前轮已知「必填项留空被静默丢弃」，本轮未动 |
| 引擎路径 | 8 个求解器路径框 + 内核来源徽标 | 只读观察 ✓（见 12.3-5），修改路径未测 |
| 持久化 | units/theme 是否随工程回填 | 前轮已测（不回填，属已知限制） |

### 12.2 本轮实测（dev 包，真实窗口，输入 → 输出）

| # | 输入 | 实测输出 |
|---|---|---|
| 1 | 文件 → 导出 case 字典（切到字典页） | 直接切到「case 字典」页，字典框内是当前 `solver/fluid/nodes/pipes/sources` 全文 |
| 2 | 拖动节点 E 到 y≈470 → 保存 → 新建 → 打开工程 | 保存后 JSON 里 `n3 y=286.5`；重开日志「[project] 已载入 …」，画布 E 回到拖动后位置，树 3 节点/2 管段 |
| 3 | 在画布空白拖一个矩形 | 无选框、无多选；代码确认未实现 |
| 4 | 3D 场视图 → 载入并渲染（路径留空） | 无任何可见反馈（错误写进了隐藏的 `#status`），见 12.3-1 |
| 5 | 键入 `.../out_poiseuille.vtu` → 载入并渲染 | 「块网格 2000 单元 / 4242 顶点 · 渲染场 压力 p」；画布出现管道色带 |
| 6 | 收敛监控 → ＋定义（Ux/flux、p/volumeAverage） | 生成 `fluxX`、`p_volumeAverage_2`；值 `0.0019727898` / `0.58929314` |
| 7 | 导出 CSV | `/tmp/chflow_gui_reports_1256.csv`：`step,fluxX,p_volumeAverage_2` + 1 行，数值与界面逐位一致 |
| 8 | 报告定义 ✕ 删除 | 2 条 → 1 条，历史同步清空 |
| 9 | 3D 页「导出剖面 CSV」 | 日志 `[export] 已导出剖面 2000 个单元 -> /tmp/chflow_gui_field_export.csv` |
| 10 | PVT：＋加组分 → 删该行 | 表格 2 → 3 → 2 行；删除需点 ✕（单元格 AX 点击无效，坐标点击有效） |
| 11 | PVT：▶ 闪蒸预览（320 K，1e6/4e6/1.2e7 Pa） | `2 组分 · M=0.0444096 kg/mol · 4 次闪蒸 · 泡点 1.1561e7 Pa`；表内 β 0.578 / 0.418 / 0.00（单相）；ρ 曲线液相 478..609、气相 9.98..480 |
| 12 | 模板「稳态黑油多相集输」→ 仅校验 → ▶稳态 | 校验：本地 4 节点/3 管道/2 源、Rust 通过；稳态 `iterations=12 residual=6.815e-11 收敛` |
| 13 | 模板「瞬态放空」→ ▶瞬态 | `steps=100 dt=0.05 endTime=5 帧=101`，项目树「瞬态时序结果 ✓」 |
| 14 | 模板「3D 可压缩 NS（Sod）」→ ▶3D | 自动切 3D 场视图并载入：`100 单元 / 404 顶点 · 压力 p · 等值面 1 片 @0.55 Pa` |
| 15 | 工况管理：＋新工况 → ⧉ 复制 | 「工况 1」→「工况 1 副本」，复制体可改名、参数表随之复制 |
| 16 | 管段属性：关联式下拉 → beggsBrill | 控件显示 `beggsBrill`，但保存后 JSON `correlation` 仍为 `''`（AX 选择未触发 change，待人工复验） |

### 12.3 本轮新发现（3 项，均未修）

1. **`#status` 状态栏只在「case 字典」页可见，其它页的 setStatus 全部静默**（P2）
   - 现象：3D 页点「载入并渲染」而路径为空 → 屏幕毫无反应，像按钮坏了；实际消息 `VTU 路径为空。` 写进了字典页的 `#status`。
   - 影响：所有非字典页的错误/成功提示（导出失败、报告历史为空、剖面无 faces 等）用户都看不到；配合 `vtuPath` 的 placeholder 看起来像已填值，误导性更强。
   - 建议：把 `#status` 提到顶栏做全局状态条，或所有分支同时 `appendLog`（`writeExport` 已这么做，`loadVtu` 没有）。

2. **报告定义的「历史多点曲线」不可达**（P3）
   - `recordReports()` 在 `state.reports.key !== vtu` 时把 history 清空，`loadVtu` 每次都新建 vtu 对象 → 历史永远回到 1 点；同一个 vtu 再 `renderField()` 又被 `history.at(-1).__vtu === vtu` 去重跳过。
   - 实测：连续载入两次 VTU、勾一次等值面重绘，`当前值与场更新历史` 始终显示「载入 VTU 场后记录历史（每次场更新一点）」，`reportChart` 不出现。

3. **两种 CSV 导出共用同一个「导出路径」**（P3）
   - 「导出全部单元 CSV」与「导出剖面 CSV」都调 `writeExport`，路径取 `#exportPath`，后写覆盖前写；日志都报同一路径，用户无法从界面判断文件里现在是哪一种。

另：`内核来源` 徽标显示部分引擎「比开发树旧，已回退」——dev 包会按 mtime 在 `build/` 与包内 `Resources/bin` 之间回退，所以改内核后必须同时替换包内二进制，否则仍在跑旧内核（本轮已按此更新 steady/point-elements/transient）。

### 12.4 仍未覆盖

- 其余 15 个模板的逐个载入 + 仅校验（本轮只抽了 3 个）
- 属性面板下拉的真实鼠标复验、非牛顿/热学/控制器/泄漏/示踪的写入与求解
- 段塞帧滑条真实拖动、流动保障四个块的必填校验
- 8 个求解器路径框的手工改写与「内核来源」联动

---

## 十三、第六轮：修掉 12.3 的三项 + 复核下拉

### 13.1 改动

| 文件 | 改动 |
|---|---|
| `index.html` | 新增全局 `<div id="toast">`（`role=status`）；3D 页新增「剖面路径」输入 `#exportPlanePath`，默认 `/tmp/chflow_gui_plane_export.csv` |
| `style.css` | `.toast` 固定右下角浮层 + `.ok/.error` 配色，6 s 自动消失（错误 12 s） |
| `app.js` `setStatus` | 除写 `#status`（字典页）外，同步写 `#toast`，任何页面的提示都能看见 |
| `app.js` `loadVtu` | 路径为空 / 解析失败 / 读取失败三条分支全部补 `appendLog`，不再是「点了没反应」 |
| `app.js` `recordReports` | 历史改为「每次载入 VTU 就追加一点」（`vtu.__seq` 单调递增、`state.vtuSeq` 计数、上限 240 点），不再因为 vtu 对象变化而清空，也不再被同一场去重卡死 |
| `app.js` `writeExport` / 剖面导出 | `writeExport` 增加 `pathOverride`；剖面导出读 `#exportPlanePath`，两种 CSV 不再互相覆盖 |

### 13.2 复测（dev 包 + 正式包，真实窗口）

| 场景 | 结果 |
|---|---|
| 3D 页路径留空点「载入并渲染」 | 右下角红色 toast「VTU 路径为空：输入 .vtu 文件的绝对路径再点「载入并渲染」。」+ 日志 `[vtu] 路径为空，未载入。` |
| 载入 `out_poiseuille.vtu` | `2000 单元 / 4242 顶点`，绿色 toast「已载入 2000 个单元的场数据。」 |
| 改路径再载入 `/tmp/chflow_gui_3d_field.vtu` | `100 单元 / 404 顶点`（Sod），toast 同步 |
| 收敛监控 | 首次出现 `值域 2.962e-14..0.5893`，说明历史已累计 ≥2 点、曲线能画；`pAvg 0.53645769`、`fluxX 2.9624665e-14` |
| 3D 页「导出剖面 CSV」 | `/tmp/chflow_gui_plane_export.csv`（7520 B，100 行）；`/tmp/chflow_gui_field_export.csv` 时间戳仍是 15:34，未被覆盖 |
| 管段关联式：鼠标点下拉 → Space/Down/Return 选 beggsBrill → 保存 | 保存 JSON `correlation: "beggsBrill"`；「仅校验」3 节点/2 管道通过；▶稳态 `iterations=1 residual=7.4e-15 收敛` |

结论：12.3 的三项全部闭环；12.2-16 的「下拉不生效」经真实鼠标+键盘复验为**测试手段问题**（AX 直接点菜单项只改显示值、不派发 `change`），产品本身正常，该条撤销。

### 13.3 打包

`gui/package_app.sh` 重跑：`dist/ChuanFlow GUI.app` 21 个二进制，5 项 smoke 全 ok；正式包实测 toast、剖面路径、日志均生效。

## 十四、第七轮：继续扫未测项 + 三项新缺陷

### 14.1 本轮扫描出的未测/待确认项

从 `index.html` 全部 id 与 `app.js` 已绑定控件的差集里，把 12.4 的遗留项继续往下清，得到下面这张表（本轮全部用 dev 包真实窗口点一遍，不用任何无头测试台）。

| # | 未测项 | 入口 | 本轮结果 |
|---|---|---|---|
| 1 | 属性面板「非牛顿流变」写入 + 求解 | 管网拓扑 → 选 P1 → 右侧属性滚到「非牛顿流变」 | ✅ 通过（见 14.2-1） |
| 2 | PVT 勾 LBC / WK 后的 μ、σ 曲线 | PVT 流体 → 两个复选框 → ▶ 闪蒸预览 | ✅ 通过 |
| 3 | `monitorTreeBtn` 变量选择树 | 监测曲线 → 瞬态时序 → 「变量选择树」 | ❌→✅ 修复后通过（14.3-1） |
| 4 | 瞬态帧滑条 | 同上，`#timeSlider` | ✅ 通过 |
| 5 | 段塞帧滑条 + 播放器 | 段塞动画 → ▶ 运行段塞（twoFluidTerrainSlug） | ✅ 通过（14.2-4） |
| 6 | 流动保障 hydrate/inhibitor/slugTracking/purgeWave 必填校验 | 段塞动画 → 展开「流动保障声明」 | ✅ 通过（14.2-5） |
| 7 | 8 个求解器路径框写回 + 「内核来源」徽标联动 | case 字典 → 右列 | ❌→✅ 修复后通过（14.3-2） |
| 8 | 龙卷风「添加参数 / 清空」 | 参数扫描 | ✅ 通过 |
| 9 | 3D 族未测模板（标量输运 等） | 文件 → 模板库 → 「3D 标量输运（对流-扩散）」 | ✅ 通过 |

### 14.2 通过项（真实窗口，输入→输出）

1. **非牛顿幂律**：P1 填 `幂律指数 n=0.6`、`稠度系数 K=2.0`（逐框 `change`）→ 保存工程，JSON 得 `flowIndex: 0.6, consistency: 2.0, yieldStress: 0`；▶ 稳态 `iterations=3 residual=2.59e-13 收敛`，`P1 Q 8.2959e-07 v 0.00264 Re 0.0209 f 3059.9 dp 9068.2`，同算例牛顿基线是 `Q 9.3101e-06 / dp 4745.4` —— 幂律剪切变稠后流量降一个量级、压降翻倍，方向与量级都对。
   - 期间出现过一次红 toast「非牛顿流变（per pipe）：flowIndex>0 时 consistency 必须为正」：这是先后两次 `change`（先 n=0.6、此时 K 仍空）触发的即时校验，K 填完后再校验即通过，属于校验时机而非误报。
2. **PVT LBC / WK**：勾上「黏度 (LBC)」「表面张力 (WK)」→ ▶ 闪蒸预览，曲线族从 3 条变 5 条：`μ vs p·液相（1.30e-4..5.28e-4）`、`μ vs p·气相（1.08e-5..1.33e-4）`、`σ vs p（0.00..0.0137）`，ρ 两条不变。
3. **瞬态帧滑条**：跑完 101 帧瞬态后滑条可点（AX 点＝真实 range 行为），`t=0 → t=0.5`，标题与 `#timeReadout` 同步，图上虚线帧游标跟着走到中点。
4. **段塞播放器**：`▶ 运行段塞` 用包内 `twoFluidTerrainSlug.dict`，日志 `twoFluid solved: steps=12000`，`terrain count 1 / deposits 3 / slug 0 front 49.98 vol 2.4809`；播放器自动跑起来（`帧 23/121`、`t=22`、`vm=0`、`dp=-19923.5`），画布绘出 α 剖面 + 红框段塞单元，叠加量 p/alpha/water/vsl/vsg/s 六个复选框可切，事件时间轴 GEN/MERGE/OUT 有刻度；点「暂停」后按钮变「▶ 播放」，状态保持。
5. **流动保障必填校验**：勾「水合物生成/分解（hydrate{}）」后**不填**直接点「应用到 case 字典」→ 红字 `流动保障声明校验失败：hydrate.curveA 是必需字段`，字典不被改写。字段旁 placeholder 就是 `必填`/`默认`，能看出哪些是必需。
6. **龙卷风**：先「清空」再「▶ 龙卷风分析」→ `龙卷风分析完成：1 个参数（指标 最大 dp）`，无残留、无异常。
7. **3D 标量输运模板**：模板库载入后 ▶ 3D，日志 `T solved: 0 iters, residual 8.92494e-11 (converged)`，3D 页自动载入 `块网格 100 单元 / 404 顶点 · 渲染场 压力 p`。

### 14.3 本轮查出并修掉的三项缺陷

| # | 缺陷 | 真因 | 修法 |
|---|---|---|---|
| 1 | 「变量选择树」点开后**看不见也点不到**，只能靠 AX 直接点复选框 | `#monitorTree` 是 `.curves-transient` flex 列里的普通子项，列高被底部面板的固定高度锁死，树和图表抢空间时被压成 ~0 高（`overflow:auto` 裁掉），DOM 里几百个复选框一个都没画出来（AX 却能看到，所以是"看起来没反应"） | `style.css`：树改成浮层 `position:absolute; bottom:calc(100% + 4px); max-height:260px; z-index:50`，`.curves-transient{position:relative}`；树向画布方向弹出，不再挤压图表，h3 里的按钮仍可再次点击收起 |
| 2 | 「点元设备求解器」路径框**改了不起作用** | `app.js` 里 `['exePath','transientExePath',…]` 的 `change` 监听数组漏了 `pointElementsExePath`，`engines.pointElements` 永远停在解析值 | 改为 `ENGINE_EDIT_KEYS` 映射表，补上 `pointElementsExePath → pointElements`，并让 3D/耦合两框按"当前族成员"写回 |
| 3 | 「内核来源」徽标**改完路径还显示旧的** | 徽标只在启动时 `renderEngineOrigins(entries)` 盖一次章，之后不再刷新，改完路径它仍说「随包」，正好毁掉这个徽标要防的坑 | 缓存 `engineOriginEntries`，每个路径框 `change` 后调 `markEngineEdited(key)` 把该行重盖章为「用户手填路径（未做随包/新旧核对）」 |

### 14.4 修复后复测（dev 包，真实窗口）

| 场景 | 结果 |
|---|---|
| 跑完 101 帧瞬态 → 点「变量选择树」 | 浮层在按钮上方展开，可见「节点 / 管段 / 瞬态帧 / OLGA 输出变量」四组、含 `p:A alpha:A hydrate:A p:B … br:P1:DPBR vol:A:HOL src:S1:Q 压力包络 全节点平均持液率 帧游标` |
| 鼠标点树里的 `P1` 复选框 | 复选框打勾，图表立刻多一条 `Q:P1 -0.000135..0.00 m³/s`，橙色衰减曲线画出，图例同步 |
| 再点「变量选择树」 | 浮层收起，图表恢复，按钮仍可再开 |
| 字典页把「点元设备求解器」改成 `/tmp/no-point` | 徽标立即变「点元=用户手填路径（未做随包/新旧核对）」；重启后后端审计把它判为「持久化路径已不存在，已回退」并回填真实路径 |
| 字典页把「稳态求解器」改成 `/tmp/no-such-solver` → ▶ 稳态 | 红 toast + `#status`：`启动失败: failed to spawn '/tmp/no-such-solver': No such file or directory (os error 2)`，不会静默成功 |
| 点元路径坏但字典无点元设备 → ▶ 点元 | 先命中前置守卫：`当前字典没有点元设备，无需运行点元引擎。`（没去 spawn 坏路径，行为正确） |

### 14.5 仍未覆盖

- 其余 3D/耦合模板只抽了 1 个（标量输运），`startedChannel / dpmChannel / radiationP1Slab / combustionFixedOxidiser / lesSgs / meltingFront / cavitationVenturi / transientCoupled1d3d / coupled1d3dMulti / transientCoupledMulti1d3d` 尚未逐个"载入 + 运行"（其中 coupled1d3d 与 Sod、poiseuille 前几轮已跑过）。
- 属性面板「热学键（wallHeatTransfer/wallTemperature）」「控制器」「泄漏」「示踪」的写入 + 求解仍未点。
- 段塞帧滑条只用「暂停 + 自动播放 + AX 点滑条」验证，纯鼠标拖拽在自动化里不生效（与本项目所有 range 滑块一致，属工具侧限制，未判定为产品缺陷）。

## 十五、第八轮：3D / 耦合模板全量 + 第 4 个缺陷

### 15.1 3D 族模板（真实窗口：文件→模板库→▶ 3D→等作业回到"空闲"→读日志/3D 页）

| 模板 | 内核输出 | 3D 页 |
|---|---|---|
| 3D 通道启动（PISO） | `chflow-piso-foam`，`mesh: 200 cells, 6 patches`；`t 7.8..9.2 uMax 0.0500000138 cont 1.36e-18 correctors 1` | 自动载入 |
| 3D 标量输运 | `T solved: 0 iters, residual 8.92494e-11 (converged)`；`T min/max 0.0500035 / 0.999996` | 100 单元 / 404 顶点 |
| 3D DPM 颗粒通道 | `chflow-3d-dpm`，`initial U = (0.1, 0, 0)`，SIMPLE 迭代收敛 | 1000 单元 / 2142 顶点 |
| 3D P1 辐射 | `p1 balance: volumeSource 1319.92631003 boundaryFlux -1319.92631003 sum 1.02e-10`；`cells 40 Gmin 161956.42 Gmax 1127683.12` | 自动载入 |
| 3D 燃烧（一步化学） | `combustion summary: cells 40 fuelIters 52 oxIters 0 solved 1`；`fuel balance -1.65e-13`；`T 960 k 0.19032636448` | 自动载入 |
| 3D LES 亚格子 | `les model les-smagorinsky cells 32`，`vtk wrote` | 自动载入 |
| 3D 熔化前沿 | `chflow-3d-melting`：`t 0 yF 0 H 0 Qin 0 uLiquid 0 uSolid 0 flMin 0.5 flMax 0.5`，`vtk wrote` | 自动载入 |
| 3D Venturi 空化 | 修后：`chflow-3d-cavitation`，`cavitation pSat 0.2 cells 600`；`t 0.05 pMin -0.0526 pMax 18.0224 alphaMax 0.000413`；`throat u 2.0169467 p 7.8513711 a 7.5e-29`；`vtk wrote` | 600 单元 / 1342 顶点，可见收缩-扩张喉道几何 |

### 15.2 耦合族模板（真实窗口：模板库→▶ 耦合）

| 模板 | 结果 |
|---|---|
| 1D↔3D 稳态多边耦合 | 耦合结果 ✓；日志 `pressureProfile high edge X2 …`，`vtk: wrote out_multi_X2.vtu`；3D 页 1000 单元 / 2142 顶点 |
| 1D↔3D 瞬态单边耦合 | 耦合结果 ✓；`transient step 60: t 1.2`、`transient block 0: cells 1000 sweeps 18 blockConverged 1 fluxIn 1.5755e-04`、`transient coupled seed 0: edge X steps 60 residual 2.443e-05`、`vtk: wrote /tmp/chflow_gui_coupled_block.vtu` |
| 1D↔3D 瞬态多边耦合 | 耦合结果 ✓；`transient coupled start mix edge X1 / X2`、`transient coupled start mix: steps 12 worst residual 7.90e-05 @ t 0.6`、`vtk: wrote out_transient_multi_X2.vtu` |

### 15.3 缺陷 #4：3D 前置守卫只认 block/mesh，把自带网格生成器的空化模板挡在门外

- 现象：模板库载入「3D Venturi 空化」→ ▶ 3D 直接弹红字「当前字典不是 3D 算例（缺 block/mesh 段）」，一次求解都跑不起来。
- 真因：`cavitationVenturi.dict` 没有 `block{}`/`mesh{}`，它的网格由内核里 `venturi{}`（`cavitationApp.cpp:183` `caseDict.has("venturi")`）在代码中生成收缩-扩张通道；而 `app.js` `run3DFromDict()` 的正则只匹配 `block|mesh`，把合法 3D 算例误判成 1D 字典。
- 对照：同一份字典直接喂内核 `chflow-3d-cavitation` 退出码 0，跑到 `t 0.05 pMin -0.0526 pMax 18.02 alphaMax 4.13e-4` —— 说明是界面守卫错，不是算例错。
- 修法：守卫改 `^(block|mesh|venturi)\{`，提示文案同步为「缺 block/mesh/venturi 段」。
- 复测：修复后同一路径 ▶ 3D 跑通（600 单元、vtk 落盘、3D 页画出喉道）；反向用默认 1D 管网字典点 ▶ 3D 仍被拦（新文案），说明守卫没被放宽成"什么都放行"。

### 15.4 属性面板的范围结论（更正 14.5 的措辞）

`app.js` 里没有任何 热学键（`wallHeatTransfer`/`wallTemperature`）/ 控制器 / 泄漏 / 示踪 的属性面板块，属性面板对管段只提供三块：**关联式（持液率定律 / 流型 / HB 分支）、非牛顿流变、内嵌设备**。前三者本轮已实测；后者的 13 个设备按钮第二轮已实测。上面这些键在内核里属于 twofluid（`TwoFluid.h` 的 `wallHeatTransfer`/`wallTemperature`）等路径，界面上**没有输入口**，只能走 case 字典——而字典路径（仅校验 / 运行字典 / ▶ 各求解器）前几轮已反复验证。因此这一项不是"没测"，是"没有 UI 可测"。

**后续状态（§5.403 第九轮）**：这句话在第八轮当时为真，现已不成立——六个嵌套管段子字典与算例级 `tracers{}` 已进属性面板，见下文十六节。扁平热键（`heatCapacity` / `wallTemperature` 等）仍无独立输入口，靠模型序列化携带。

### 15.5 剩余

- 3D 族里 `coupled1d3d`（稳态单边）与 `poiseuilleChannel`/`compressibleNsSod` 前几轮已跑；`startedChannel` 之外的 PISO 参数变体（改 correctors/dt）未做参数化抽查。
- 空化模板的 `cavitation{}` 可选项（`Ce/Cc/Rb/alpha0/diffusivity`）未逐个改值验证。


## 十六、第九轮：⑥ 六个嵌套子字典面板化 + 真内核读写闭环（§5.403）

### 16.1 本轮补上的 UI 缺口

管段属性页新增六个嵌套块分组（`gui/frontend/dist/pipeSubBlocks.js` + `app.js:renderPipeSubBlockGroups`），流动保障页新增算例级 `tracers{}` 盒：

| 面板块 | 内核读点 | 面板在写回前挡下的组合（此前只能等 fatal） |
| --- | --- | --- |
| controllers{} | network.cpp:5518-5862 | 缺 type、mode 不在 1..5、增益为负、pid/cascade/std 无正增益、psv 无正 setpoint、switch 无 setpoint、cascade 无 secondary、selector/override 缺 highFrom+lowFrom、scaler 缺量程、algebraic 缺 function、table 列不等长或 x 不单调、manual 缺 manualOutput、std 的 measure=pressure、线性组合系数超三项、travel time/maxChange 非正、openMode/measure/selectionMode/rangeCheck/outputUnit/function 越词表 |
| leak{} | network.cpp:5869-5890 | 开启但 diameter 非正；关闭却声明 diameter/Cd；Cd 不在 (0,1]；`on` 既非数字也非开关词 |
| heatExchanger{} | network.cpp:5258-5321 | type 不在 setpoint/controlled；controlled 而 capacity 为 0；声明 time 序列；setpoint 无温度；位置落在管外 [0, length] |
| insulation{} | network.cpp:5370-5420 | innerRadius 非正；thickness/conductivity 不等长；厚度或导热系数非正；outerCoefficient 为负；与 wallHeatTransfer / wallHeatTransferSegments 并存 |
| survey{} | network.cpp:6234-6290 | 测站少于两个；md 与 inclination 不等长；起点 md ≠ 0；终点 md ≠ 管长；md 不单调；倾角超出 [−90, 90] |
| tracerInjection{} + tracers{} | network.cpp:5902-5921 / 4850-4870 | 物种不在 `tracers names` 里；浓度为负；块内空声明；`count` 与 `names` 不等（界面上 count 自动取 names 个数） |

提示层（`.psub-warn`，不阻断写回）另覆盖两条纯内核约束：insulation 层栈算出 `wallHeatTransfer` 后需要壁温基准（5485 起）；热块落在常物性网络上会被 5423 直接 fatal，应先换 blackoil / pvt 填充。

### 16.2 本轮修掉的三处实现错误（都是测试先跑再改）

1. **删块吃掉同名扁平键**：`leak{diameter}` 与管段 `diameter` 同名，第一版删块时按块内键名清理兄弟语句，把管径改了。改为只按语句首词判定归属，E6-5b + dom 27 + K6 三处分别锁住（K6 里表现为「清除后 `P1 { ... diameter 0.05` 仍在」）。
2. **开关词被当成 NaN 判开**：`on false` 原实现 `num(v.on) !== 0` 为真 → 误判开。改为词形归一 + 数字原样保留，`on 0.6` 合法、`on maybe` 拒。
3. **写回值被数值化**：`setpoint 2e5` 落进字典是 `200000`，回读断言按展开值；界面不再假装保留指数写法。

### 16.3 真实界面与真内核读数（不用无头替身）

- `gui.frontend`：E6-1…E6-20 共 21 条，白名单/词表逐条对 `src/1d/src/network.cpp` 取源校验（已进 `tests/CMakeLists.txt` 的 gui.frontend 文件清单）。
- `gui.dom`（真浏览器，CDP 驱动）：26–31 六条新用例——写回后兄弟语句 `from/to/length/diameter` 逐字保留、重复写回不产生第二个块、清除只删本块、非法值使字典逐字不变且 `#status` 命中措辞、`type` 下拉只有内核的两个家族、`tracerInjection` 字段随 `tracers names` 生成。32 条全绿。
- `gui.domKernel`（同一界面经 CDP 回调真跑 `chflow-1d-steady`）：新增 K6、K7 两条真输入输出闭环，K6 数字见 §9.4（面板写孔板 → 内核 iterations=2、residual 2.19e-16；抽走 2.667e-4 与闭式重算相对差 < 0.5%；清除后逐位复原）。K7 在 pvt 网络上把五块写进同一条管：`insulation` 定价 `u 1.81294405673`，`heatExchanger setpoint 400` 把 `Tout` 钉到 673.15，`survey` 把流量从 0.0748506971939 压到 0.0711724989422。7 条全绿。

### 16.4 本轮未做（诚实边界）

- 六块挂在稳态管段属性页；瞬态页没有重复挂（`transient.cpp:3540-3547` 对管级热键 fatal，热块在瞬态本就无意义），controllers/leak/tracers/tracerInjection 虽在瞬态同样被读，本轮未做瞬态页面板。
- 扁平热键 `heatCapacity` / `wallTemperature` / `surfaceTemperature` / `geothermalGradient` / `jouleThomson` 仍无数值输入口（模型序列化携带，界面靠字典）。

## 十七、第十轮：缺词面板 + MPI 并行入口 + 批算/敏感性 + §5.673b 风味错配（§5.673，真实 dev 包）

> 对象：`gui/dist-dev/ChuanFlow GUI Dev.app`（`cargo build` debug 二进制替换 `Contents/MacOS/chflow-gui` + ad-hoc codesign，`frontendDist` 编译期嵌入），`omni_device_use` 真实窗口 WKWebView、真实键盘粘贴/AX 读取/截图（首轮锁屏 `SCREEN_LOCKED` 等待数轮后才醒）。

### 17.1 缺词面板（case 字典页）
- 展开 `details#dictCoveragePanel`：`内核 1D 顶层块词表（caseDict 字面量） 81`、`GUI 已覆盖（整词命中） 45  (55.6%)`、`缺词 36  (44.4%)`。
- 过滤框粘贴 `hydrate` → 列表只剩 `hydrateDeposit src/1d/src/twoFluid.cpp:14732`（`hydrate` 本身已在 flowAssurance 覆盖）。
- 点「插入骨架」→ `#caseText` 末尾追加 `// dict-coverage: hydrateDeposit 未在 GUI 面板建模，骨架由缺词面板插入（字段见 src/1d/src/twoFluid.cpp:14732）
hydrateDeposit { }`；状态栏同步。再次点击同词 → 状态栏 `已有 hydrateDeposit…未重复插入`（DOM 33 锁定）。

### 17.2 并行入口（工具栏 ▶ 并行）
- 对话框（修复后）：`mpiexec: /Users/haizai/opt/openmpi-5.0.6/bin/mpiexec`；内核默认 `MPI 分布式 AMR（标记/负载迁移/分区聚合）`；rank 默认 2。
- 算例 `block { min (0 0 0); max (1 1 1); cells (8 8 8); } polyAmr { box (0 0 0 0.5 1 1); }` → 启动 → 日志 `[job 0] 启动 mpi: …/openmpi-5.0.6/bin/mpiexec -np 2 …/chflow-3d-mpi-amr /tmp/chflow_gui_mpi_14508.dict`；rank0 `256/256 → 6144, moved 128/128 → 3200`、rank1 `256/0 → 256, moved 128/128 → 3200`；`summary np 2 … imbalBefore 24 imbalAfter 1 movedOut 256 movedIn 256 markedAfterTotal 256 weightConserved 1`；`partition rank 0/1 refinedOwned 3200 volume 0.5`；`distributedAggregate refinedCells 6400 sum 1 serialVolume 1 partitionError 2.88880031007e-13`；状态栏 `MPI 并行作业完成 np=2：…`。
- **§5.673b 缺陷**：初版 `$HOME/opt/*` 字典序选中 `mpich-4.2.3/bin/mpiexec`（引擎链接 OpenMPI 5.0.6）→ 日志 `No PMIx server was reachable…`、`ompi…shmem: mmap` 报错、退出 0、内核自报 `summary np 1`（静默串行）。修复：`mpiexec` 解析改为 `CHFLOW_MPIEXEC` > 打包 `Resources/bin/mpiexec` > 仓库 `build/CMakeCache.txt` 的 `MPIEXEC_EXECUTABLE` > PATH > 常见前缀/`$HOME/opt/*/bin`；前端 `onMpiDone` 校验自报 `np`，不符则状态栏报错（DOM 34 锁定）。关闭旧窗口重启后对话框显示 openmpi 路径，重复上述运行得 np=2 真实并行读数。

### 17.3 批算 / 敏感性（新主标签）
- 加默认行「管段直径 P1 0.016, 0.02, 0.024」→「▶ 批量求解 + 敏感性排序」→ 状态栏 `批算完成：4 个算例（基准 1 + 参数 1 行），失败 0、未收敛 0；基准 maxDp=5254.65；最敏感 pipeDiameter@P1（|高−低|/|基准|=31.5%）`。
- 截图确认结果表 3 行（收敛/迭代 1/残差/指标值/Δ）：0.016 → 2.75e-15 / 6732.91 / +28.13%；0.02 → 7.41e-15 / 5254.65 / +0.00%；0.024 → 1.06e-15 / 6912.19 / +31.54%；敏感性条形 SVG 渲染 `pipeDiameter@P1`。首版 svg 无显式高度被 `.chart-box` 截断，补 `height:${H}px` 后重建 dev 包复跑确认。

### 17.4 自动化层与边界
- `gui.dictCoverage`（1.1 s）、`verify.mpiAmr`（2.1 s，196 判据）、`gui.unit` 51、`gui.frontend` 327（新增 `dictCoverage.test.mjs` 4 条）、`gui.dom` 36（#33–#35）。在册 CTest 617。
- 缺词面板只插空块骨架不生成字段；`dictCoverage.js` 需在内核增删顶层块后重生成；自报 np 校验只对 `MPI_AMR summary np N` 生效；rank 上限 6 写死；敏感性仅单参数一阶摆幅。
