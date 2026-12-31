# ChuanFlow 剩余 P0 / P1 可执行开发计划

> 基线：`main` @ `5d7490c`（§5.542 PVTWINV，在册测试 503）；进展：§5.543 LIMIT / §5.544 LIMITERIMP（限制器两臂齐备）、§5.545 INTERMOM（跨相动量通量两臂）、§5.546 PTHMOM（`phaseThermal` 相变 Γ 的动量耦合）、§5.547 LIMBND（限制器覆盖边界 face 与 `fFaceC` 侧支）、§5.548 FULLCPL（两流体五排全耦合块 Newton `[uG,uL,α,mG,T]`）、§5.549 TFLZONE（瞬态多流体区 `fluidZones{}` PVT 字典组成映射 + 逐区耦合/滞后闪蒸路由）、§5.550 GASCOMP（气相独立组成示踪 `composition{ gasComposition true; }`：`gY_k` 质量分数随气相质量通量迎风输运并定价 PR 压力）、§5.551 FEEDSRC（分布进料 `liquidVelocity`/`gasVelocity`/`temperature` 动量/能量源）、§5.552 ZONEPVT（瞬态多流体区逐区两相 PVT 表 `fluid pvt { pressure; rhoL; rhoG; muL; muG; }`：气相库存密度经 rhoG(p) 反演压力并查表 rhoL/muL/muG 路由相物性/动量/热步）已落，在册测试 513；§5.553 STEADY（P0-3 第一增量）可压稳态伪时间推进 `steady{}`（局部/全局时间步 + CFL 自适应，十键必给、与 `time{}` 互斥、强制 `implicit{}`、与黏性/热流互斥）与准一维喷管 `nozzle{}`（`A(x)` 面积表、`A(x_f)` 面/`A(x_c)dx` 体 + `p dA/dx` 源，一维 x 单块网格校验），跨音速喷管解析锚 `verify.compressibleTransonic` 80 项（Mach 均值/最大误差 0.0132/0.0257、壅塞质量流比 0.982、local 78 vs global 124 同不动点场差 3.1e-7、恒定 cfl=1 300 次停 1.89e-5 vs 自适应 78 次达 1e-8、40→80 格误差比 0.50/0.51/0.51/0.50、steady+lusgs 66 次同解、既有隐式 Sod 时间臂不变、19 条拒收），在册测试 513→514；§5.554 REALTRANS（P0-3 第二增量）交付多组分 PR 混合物（`pengRobinsonMixture`：内置组分表按名、声明组成/cpA/cpB、常量 kij 对、可选逐组分 Mathias-Copeman/Twu α 臂；纯 PR 亦可挂 `alpha{}`）、逐格温度/压力相关输运（`transport{}`：LBC 黏度 + Prandtl/Eucken/modified-Eucken/Stiel-Thodos 导热，`Field<scalar>` 系数核按 owner 格取值）与 `thermoProbe{}` pvt::phFlash (p,h) 探针路由，`verify.realGasTransport` 194 项（独立 Python 重推 T/c 7.0e-12、LBC/Eucken μ/κ 8.6e-12、α/a_mix 二阶导有限差分自证、纯 CO2 MC/Twu 跨 Tc、5 输运变体、EOS-only 孪生无黏守恒、phFlash 对独立焓二分、27 条拒收），在册测试 514→515；§5.555 COMPMULTI（`mixture{}` 多组分 idealGas/PR HEM + `reaction{}` 单步 Arrhenius + slab/circle 初始区，`verify.compressibleMultiphase` 897 项 + 41 拒收，在册测试 515→516）；§5.556 NETLIVEFLASH 已交付 compositionTracking{} 在 liveFlash compositional 流体上的逐管混合组成区（每管自有 live-flash 状态逐站 tpFlash+LBC+WK，verify.networkCompositionLiveFlash 260 项/10 拒收，旧 networkCompositionTracking 199 项/15 拒收，在册测试 516→517）；§5.557 PVTZONELF 已交付 fluidZones{} 静态多 PVT 文件区接受 liveFlash true 区文件（逐管逐站 PR tpFlash+LBC+可选 WK σ、不生成 rho/mu 表，fluidZoneLiveFlash 行 + flashStation/sigmaOutlet；verify.networkFluidZoneLiveFlash 192 项/14 拒收，旧 networkFluidZones 94 项/13 拒收，在册测试 517→518）；§5.558 EESHARP/EGROUP 已交付 Euler-Euler 界面压缩（`interfaceSharpening{ cAlpha; }`）与大小泡双群（`sizeGroups{}` 数密度输运 + 显式体积守恒转换 + 按群 Schiller-Naumann 曳力 + checkpoint 携带；`verify.eulerEulerInterface` 93 项/16 拒收，在册测试 518→519）
> **2026-12-24 本轮增量（§5.652–§5.657，在册 594→598）**：P1-10 交付 SAS/v2-f 场级模型与 `wallFunction` 求解器开关（`verify.fieldTurbulence` 扩至 22 项/6 拒收）；P1-12 交付 3D 燃烧 EDC / β-PDF flamelet / detailed `Yf-Yr` 链路（`verify.combustionField` 16 项/4 拒收）；P1-11 交付 `dpm` 场级破碎/聚并/DEM 接触与 QMOM 兼容 PBM 矩报告（`verify.dpmFieldPopulation` 14 项/2 拒收）；P1-1 交付 `zoneTracking{}` 跨区混合/前缘/管内存留诊断（`verify.zoneTracking` 9 项/2 拒收）；P1-14 交付矩形底面棱柱层 Gmsh 生成与 1:2 非共形 `fvMatrix` 扩散求解并接入 `simple-foam`（`verify.meshFrontEnd` 11 项/2 拒收）。AMG/GPU 与 G5 外部真值按约束未动。
> **2026-12-24 深度复评补记**：按当前 HEAD + §5.647 实测，平台骨架与内核已落地但仍属研究/中试级：3D 约 24 个场级/带网格 app、60+ 点元/工具 app，MPI 仅单相不可压，3D 无前处理；1D 稳态热力壁面/JT/换热器拒收、MAP/PGL 为切片/扫描表；耦合 3D 块不支持 VOF/EE 且单进程。逐项清单见 `产品定位符合性排查.md` §12。本轮 §5.648–§5.651 已补：`linearSolver gmg` 接入 `fvMatrix` 压力方程、LRR/SSG/动态 Smag/WMLES 进入主求解器场级湍流、VOF↔DPM 场级源项与可压 VOF 压力方程、GUI 3D 引擎族 11→18 及 3D 表单/网格质量视图；在册 591→594。SAS/v2-f、DPM 破碎聚并/DEM 场级、MPI/GPU/并行 AMG 仍余，详表以下文为准。
> **2026-12-24 第四轮增量（§5.659，在册 599→602）**：P1-9 诊断 `version/adaptiveDt/errorEstimate/forceCoeffs/outputTime/yPlus` 接入 SIMPLE/PISO 主求解器；P1-10 新增 enhanced/scalable 壁面函数族与 y+/wallShear 场输出；P1-11 补 DPM 持续子粒轨迹/多步软球 DEM、空间 PBM `M0..M3` 输运与 Wood 闭式统一；P1-14 曲面三角网棱柱 Gmsh、整体 Schur 非共形补求、网格质量门禁；P1-15 新增 `chflow-3d-mpi-physics`（α/T/k/ε/p-ρ halo 分布式输运，1/2/3 rank 摘要一致）；P1-16 通用结构动力学 `chflow-3d-structure`、混合界面多面体 AMR `chflow-3d-poly-amr`、并行 2-rank 非一致界面 `chflow-3d-mpi-nonconforming`；P1-17 PR 相臂进入 VOF/VOF-comp/Euler-Euler 场级压力密度反馈；P1-18 FWH/四极子/宽带接入 PISO 时程采样。新增 3 个 checker 共 84 项/15 拒收（`verify.p1DiagnosticsAcoustics`/`verify.p1PrDpmMesh`/`verify.p1StructurePolyAmr`）。边界：MPI 未做压力-速度耦合，AMG/GPU 未动，G5 待用户实测数据，多组分 kij/phFlash 未入场级 PR 相臂。
> 依据：[GAP_AUDIT_2026-12-16.md](GAP_AUDIT_2026-12-16.md)、[产品定位符合性排查.md](产品定位符合性排查.md)、[README.md](README.md)
> 生成日期：2026-12-20

## 0. 口径与排序原则

### 0.1 已由 §5.479–§5.542 收口、本计划不再重复立项
- 3D 隐式可压/耦合求解器首批（Newton–Krylov + PR 真实气体）、隐式开边界、LU-SGS 预条件、原生 GMRES(m)+ILU(0)（§5.479–§5.490）
- 统一 PVT 进 3D 能量/多相与变密度 EOS 动量（PVT3D/PVTMP/VARDEN，§5.480–§5.490）
- 两流体 PR EOS/声学/活闭合/完整传质/网络环路、恒温/非等温组分、瞬态黑油、分布进料、孔隙与降阶三相已有多项落地（§5.516–§5.534）
- realizable/RNG k-ε、SA/Wilcox k-ω/BSL/γ-Reθ/DDES/IDDES、Euler-Euler 虚拟质量/升力/壁面润滑/相间换热相变、QUICK/NVD/WENO5、restart/checkpoint、CGNS/EnSight/Fluent 写出、滑移网格/overset/弹性壁面 FSI（§5.491–§5.501）
- 地面设施多批点元（多级压缩/加热炉/TEMA/除雾器/液滴沉降/多壳程/壳型）、ESP 高级与瞬态、BWRS/API SRK、组分追踪、多流体区（稳态）、Arps、砾石充填、瞬态站场容器/机械、一般环路瞬态与驱动、3D `slip/movingWall/massFlowInlet/profile` 边界、Whitson 三族矩反演（§5.502–§5.542）

### 0.2 优先级定义
- **P0**：对标 OLGA/Fluent 核心主张尚未闭合，或卡住其他任务的求解器/物理底座。
- **P1**：工业覆盖度与外部可信度缺口；按「依赖前置 → ROI → 可验证性」排序。
- **P2 不在本计划内**：PVT 二源核实失败的族、人工举升残余、油田级规划/UQ、辐射非灰/光谱、井筒套管分布等，留待后续。

### 0.3 全局执行纪律（每个任务包必须满足的 DoD）
1. **opt-in**：新能力用新区块/新键/新枚举值显式开启；缺省/删除新键的输出与当前 HEAD 逐字节一致（checker 必须含孪生对照）。
2. **独立验收锚**：新增 `tests/check_<feature>.py` + `tests/cases/<feature>/case.dict`，在 `tests/CMakeLists.txt` 注册 `verify.<feature>`；checker 用 Python 独立重推公式/守恒，不调用被测实现自身。
3. **拒收优先**：畸形声明、越界值、互斥键必须 `cfFatal` 响亮拒收，并在 checker 中逐条实测。
4. **公式来源纪律**：经验相关式至少 2 个独立公开来源交叉核实；核实不了只登记边界，不落码、不伪造。
5. **完整回归**：包内跑 `ctest --test-dir build` 全量（当前基线 503 项），新包只增不减；与既有功能交集处跑窄回归。
6. **文档同步**：`README.md` 增 §5.543 起的条目（含诚实边界）；`GAP_AUDIT_2026-12-16.md` 顶部进展行追加本包交付摘要与在册测试数变化。
7. **提交粒度**：一包一提交；提交信息 `5.xxx (CODE): <摘要>`；先代码+测试+文档，再推送。

---

## 1. 总览：分波次执行

| 波次 | 任务 | 领域 | 规模 | 依赖 | 出口标准 |
|---|---|---|---|---|---|
| W1 | P0-1 | OLGA 两流体全耦合 | XL | 无（复用 §5.522–§5.534 基元） | 全耦合算例守恒 + 大 dt 稳定 + 默认逐位不变 |
| W1 | P0-2 | OLGA 瞬态多流体区与全组分 | L | 无（复用 §5.516–§5.525） | 跨区组成混合/气相示踪/源项闭合 |
| W1 | P0-3 | Fluent 可压与高马赫收尾 | L | 无（复用 §5.479–§5.490、§5.447、§5.495） | 跨音速加速 + 真实气体输运 + 可压多相/反应 |
| W2 | P1-1 | 管网组分与多流体区（网络侧） | M | P0-2 部分复用 | 稳态全组分混合、逐管 liveFlash 区、界面追踪 |
| W2 | P1-2 | OLGA 传热与相变 | M | 无（复用 §5.521/§5.528/§5.534） | 流型判据、夹带、Rohsenow/Nusselt、Tsat(p)、体积源 |
| W2 | P1-3 | 地面设施与站场容器内件 | M | 无（复用 §5.502–§5.514、§5.535） | 湿气压缩修正、聚结内件、容器分离/夹带/闪蒸 |
| W2 | P1-4 | 流动保障机理深度 | L | 无（复用 §5.515 等） | 硫酸盐动力学、H2S/NORSOK 腐蚀、沥青质沉积、弯头侵蚀 |
| W2 | P1-5 | 统一/三相机理多相模型 | L | 无（复用 OLGAS-steady/TUFFP-steady 骨架） | 统一模型骨架 + 三相闭合关系 + 极限/守恒锚 |
| W3 | P1-6 | 复杂井筒、完井与储层耦合 | XL | P1-5 可选 | 分段压裂网络、相对渗透率/水锥、井筒-储层耦合、历史拟合 |
| W3 | P1-7 | 段塞路由与瞬态段塞捕集器 | M | 无（复用 §5.533/§5.535） | 多分支网络/立管段塞路由、捕集器瞬态液位/联锁 |
| W3 | P1-8 | OLGA 流动保障双向强耦合 | L | P1-2/P1-4 | 热力学-传热-沉积/剥离闭环收敛与守恒 |
| W3 | P1-9 | OLGA 数值与输出面 | M | P0-1 | 自适应刚性时间步 + 输出变量面补齐 |
| W4 | P1-10 | Fluent 湍流模型残余 | L | 无 | v2-f/RSM 变体/SAS/WMLES + 壁面函数族 |
| W4 | P1-11 | Fluent 多相残余（VOF / EE / DPM / PBM） | XL | 无 | 可压 VOF、耦合相间源项、界面锐化、PBM 在线耦合 |
| W4 | P1-12 | Fluent 燃烧与化学 | XL | P1-10、P1-11 可选 | 详细机理输运、flamelet/EDC、点火/火焰速度、NOx/soot |
| W4 | P1-13 | Fluent 传热与 CHT 残余 | L | 无 | 沸腾/冷凝、接触热阻/壳导热、多区辐射换热 |
| W4 | P1-14 | Fluent 网格、BC 与离散残余 | L | 无 | CAD/几何修复、边界层 prism、非共形映射界面、稳态带回流压力出口 |
| W4 | P1-15 | Fluent 线性代数与并行 | XL | 无 | 稀疏直接解、几何多重网格、并行 AMG、MPI 覆盖面、GPU 内核 |
| W4 | P1-16 | Fluent 动网格/FSI/AMR 残余 | L | 无（复用 §5.501） | 结构动力学/附加质量、自动重划、多面体 AMR、并行非一致界面 |
| W5 | P1-17 | 3D/耦合统一 PVT 残余与通用场级耦合 | L | P0-3、P1-15 | 混合物 PR 路由、bindings 接入、场级双向耦合/联合仿真 |
| W5 | P1-18 | Fluent 旗舰物理族尾项 | L | W4 | 气动声学 FW-H/宽带噪声、等离子/电池、高保真燃烧链路 |

> 并行车道：1D/Pipesim/OLGA 车道（P0-1、P0-2、P1-1–P1-9）与 3D/Fluent 车道（P0-3、P1-10–P1-18）代码面基本不重叠，可并行推进；W2 内 P1-2/P1-3/P1-4 可并行；W4 内 P1-10/P1-13/P1-14/P1-15 可并行。

---

## 2. P0 任务卡

### P0-1 两流体完整耦合瞬态求解器
**目标**：把声学、相动量、能量、传质从「分块/显式/滞后」升级为可选的完整耦合块 Newton/Newton–Krylov；补齐高精度限制器与跨相动量通量。

**现状**：`sixEquation{ implicitPV true }` 已有 `[uG,uL,α,mG]` 块 Newton（§5.522/§5.523）；`acoustics{ nonlinear true; implicit true; }` 已有 2×2 块三对角隐式中点（§5.524）；`thermal{ phaseThermal{} }` 已有双温度+壁面沸腾/冷凝（§5.534）；`waterPhase{ waterMomentum/threePhaseConservation }` 与乳液本构已落地（§5.530–§5.532）。§5.543/§5.544 已补 MUSCL/TVD 限制器到显式臂与 `implicitPV` 隐式臂（α 与相速度面重构，`limiter none`/删键逐字节不变；隐式臂斜率滞后 `Xc=Xold`，`fFaceC` 支与边界仍一阶）；§5.545 已补跨相动量通量（`sixEquation{ interphaseMomentum true; }`，显式臂旧态 Γ/供体速度进 2×2 右端，隐式PV 臂复用 5.487 Newton 迭代点 Γ/精确 α/m 列，仅随 massTransfer 闪蒸 Γ 计价）；§5.546 已补 `phaseThermal` 壁面沸腾/冷凝 Γ 的动量耦合（`phaseThermal{ momentum true; }`，dynamic 约化滑移与 full 的 vM 固定气相动量行两支；sixEquation 与 phaseThermal 仍互斥）。§5.547 已把 MUSCL/TVD 限制器扩到边界 face 与隐式 `fFaceC` 冻结迎风侧支（五处斜率线性外推鬼格、边界面态夹 `[0,1]`、显式出口 `gvol=vM−F` 保恒等；`limiter none`/删键逐字节不变）。§5.548 已补 `sixEquation{ implicitPV true; fullyCoupled true; }` + `thermal{}` 的五排全耦合块 Newton（`[uG,uL,α,mG,T]`，活态理想气体压力含 `dp/dT` 精确列、能量行接收容量相焓对流/壁面换热/潜热 `LΓ`/容量导数列，跳过 `thermalStep`；phaseThermal/htc/formation/hydrate/wax/freezeout/realGas/blackOil/非隐式传质/saddlePoint 拒收）。缺：双温度 `phaseThermal`、PR 真实气体/黑油、`htc`/`formation`/相变潜热源与声学层回写尚未并入同一块；多流体区/全组分与 Fluent 可压仍属 P0-2/P0-3。

**代码落点**：
- `src/1d/include/cf/1d/TwoFluid.h`、`src/1d/src/twoFluid.cpp`（状态向量、残差/雅可比装配、高阶重构、限制器、跨相通量）
- `src/1d/src/transient.cpp`、`src/1d/apps/twoFluidApp.cpp`、`src/1d/apps/transientApp.cpp`（入口与控制项）
- `src/common`（复用 `BlockTridiagonal`/`solveBlockTridiagonal`，必要时扩展块大小可变/稀疏块求解）

**执行步骤**：
1. **盘点挂接点**：在 `twoFluid.cpp` 标出当前 `assembleImplicitPV`、声学块、`phaseThermal`、传质/相变、三相守恒的残差与雅可比装配函数，画一张「状态变量—残差行—当前归属」表，确定统一未知量顺序与门控键。
2. **限制器与跨相动量通量（显式臂先行）**：给 α 与逐相速度加 MUSCL/TVD 重构（minmod/vanLeer/MC/superbee，参考 3D §5.427/§5.495 词表）；增加跨相动量通量（界面质量交换携带相速度）项，默认关关闭时逐位走旧路。**进展**：§5.543 显式臂限制器（`verify.twoFluidSixEqLimiter`）、§5.544 `implicitPV` 臂限制器（`verify.twoFluidSixEqLimiterImplicit`）、§5.545 跨相动量通量显式/隐式PV 两臂（`verify.twoFluidInterphaseMomentum`）、§5.546 `phaseThermal` 相变 Γ 动量耦合（`verify.twoFluidPhaseMomentum`，dynamic/full 滑移两臂）、§5.547 限制器边界 face 与 `fFaceC` 侧支覆盖（`verify.twoFluidSixEqLimiterBoundary`）、§5.548 五排全耦合块 Newton（`verify.twoFluidFullyCoupled`，72 项）已落。
3. **全耦合隐式**：新增 opt-in（建议 `sixEquation{ fullyCoupled true; }` 或 `implicitPV{ coupled { ... } }`），把 `[uG,uL,uW,α,p,ρ,T]`（按声明裁剪）并入一个块 Newton，雅可比块三对角 + 邻接列；压力取 EOS 活态、温度/传质耦合项进同一残差；全局化用 Armijo 阻尼，线性求解复用块三对角或 Newton–Krylov。**进展**：§5.548 已交付 `sixEquation{ implicitPV true; fullyCoupled true; }` + `thermal{}` 五排 `[uG,uL,α,mG,T]` 块 Newton（活态理想气体压力含 `dp/dα/dp/dmG/dp/dT` 精确列、能量行接收容量相焓对流/壁面换热/潜热 `LΓ`/容量导数列、`BlockTridiagonal` 扩 m>4 通用路径、Armijo 阻尼与冻结系数协议、跳过 `thermalStep`，缺省/删键逐字节不变，14 条拒收；`verify.twoFluidFullyCoupled` 72 项）；未并入双温度 phaseThermal、PR 真实气体/黑油、htc/formation/相变潜热源与声学回写。
4. **解耦/退化守卫**：未声明新键、`implicitPV false`、单相/等温/无相变时走既有路径并逐字节一致；对未支持的组合（如 `fullyCoupled` + 未知闭合、与 `flashFeedback` 冲突等）响亮拒收。
5. **验收锚（建议 `verify.twoFluidFullyCoupled`）**：
   - A 守恒：闭管多相+传热+传质算例逐帧质量/能量/体积闭合到机器量级；
   - B 大 dt：声学 CFL>1 且 holdup 对流 CFL>1 下稳定收敛（`acoustic CFL ≈ 375` 量级沿用 §5.449 口径）；
   - C 与参考解：细 dt/显式极限趋同（Richardson 或独立 Python 重推）；
   - D 默认路径逐字节孪生；E 拒收清单逐条实测；
   - F 性能回归：既有两流体全量测试不退化。
   **进展**：§5.548 已交付 `verify.twoFluidFullyCoupled` 72 项覆盖 A–F（A 五排残差闭合 R1 4.7e-10/R2 6.0e-10/R3 2.5e-13/R4 4.9e-12/R5 1.0e-6 W + 质量/持液率/能量账 4.5e-14/4.9e-14/5.4e-12；B 声学 CFL 310 + 对流 CFL 4.8..24.5 三步收敛；C dt 折半一阶比值 ~2.0 与分块滞后一步/潜热反馈；D 默认路径逐字节孪生；E 14 条拒收；F 两流体窄回归 84/84）。
6. **文档**：README §5.543+ 条目 + GAP_AUDIT 进展行 + 在册测试数。

**风险/边界**：全耦合非线性强，需保留分块路径作为 fallback；声学层目前「只报告不回写平均态」的边界要在新耦合中显式改判并留证；随机/相变闭合必须给来源或登记边界。

---

### P0-2 瞬态多流体区与全组分热力学
**目标**：补齐瞬态跨多 PVT 文件的多流体区、逐区闪蒸/相平衡、气相独立组成示踪，以及分布进料的动量/能量源。

**现状**：`fluidZones{}` 稳态跨多 PVT 文件（§5.525），§5.549 起瞬态路径也支持 `fluidZones{}`（PVT 字典组成映射到沿程区间 + 逐区 `coupledFlash` 覆盖路由，区文件只消费组成，tabulated/黑油/常物性拒收）；`composition{ zones{} }` 已有沿程初始流体区（§5.516）；`composition{ coupledFlash true }`（§5.517）；`blackOil{}`（§5.518）；`feed{}` 为显式算子分裂、无动量/能量源（§5.519）。§5.550 起气相也支持独立组成示踪（`composition{ gasComposition true; }`：`gY_k` 质量分数随 `gmflux` 迎风输运，PR 压力按 `massToMole(gY)` 定价）；§5.551 起 `feed{}` 支持可选动量/能量源（`liquidVelocity`/`gasVelocity` 进集总动量行、`temperature` 进单温度热方程）；§5.552 起区文件可带两相 PVT 表（`fluid pvt { pressure (…); rhoL (…); rhoG (…); muL (…); muG (…); }`：区单元压力由气相库存密度经严格递增 `rhoG(p)` 分段线性夹持反演，`rhoL/muL/muG` 按 p 查表并路由相密度/黏度/声速/压力边界/滑移惯性/曳力/热步容量，带表无 `compositional{}` 时继承案例 `compositionZ0`）。仍缺：三相瞬态。

**代码落点**：`src/1d/src/twoFluid.cpp`、`src/1d/src/transient.cpp`、`src/1d/include/cf/1d/TwoFluid.h`、`src/pvt`（多区 PVT 表/闪蒸接口）、`src/1d/apps/twoFluidApp.cpp`。

**执行步骤**：
1. 复用 `fluidZones{}` 的稳态解析口径，在瞬态路径增加沿程区间→PVT 文件/组成 z 的映射；区间界面做组成混合（按摩尔/体积通量守恒）与状态刷新。
   **进展**：§5.549 TFLZONE 已交付——`fluidZones{}` 区文件组成 z 按名映射到案例 `compositionNames` 并逐格写入 `compZ_`，跨区界面混合复用液相迎风输运（`alpha·z` 内容账与全局组分账闭合，判据 ≤1e-12）；与 `composition.zones{}` 孪生去声明行逐字节相同。
2. 逐区 `liveFlash`/`coupledFlash` 路由：每格按所属区取 PVT，闪蒸结果进入压力/密度/动量（沿用 §5.517 固定点+总导数列）。
   **进展**：§5.549 已交付逐区 `coupledFlash true|false` 覆盖路由（`coupledFlashAtCell` 统一驱动 `compositionStep`/`cellPressure`/`acousticGasSpeed2`/六方程 `implicitPV` 压力列/传质刷新；Light 耦合固定点 8.5e-12、Heavy 滞后关系 6.7e-13、互换覆盖孪生逐字节相同）；§5.552 ZONEPVT 已补逐区 PVT 表物性路由（`fluid pvt` 两相表 `pressure/rhoL/rhoG/muL/muG`，表区单元压力由 `mG/((1−α)dx)` 经 `rhoG(p)` 反演、`rhoL/muL/muG` 查表并路由 `compositionLiquidDensity`/`cellPressure`/`acousticGasSpeed2`/`ghostGasDensity`/`liquidViscosityAt`/`gasViscosityAt`/滑移惯性/`waterSlipStep`/`interfacialDragC`/输运 trace/`thermalStep` 容量；与 `sixEquation`/`acoustics`/`slugTracking`/`terrain`/`purgeWave`/`flashFeedback`/feed 速度温度源/案例 PR EOS 拒收）。
3. 气相独立组成示踪：给气相增加组成/示踪标量输运（迎风、有界、与液相传输一致），补守恒账。
   **进展**：§5.550 GASCOMP 已交付——`composition{ gasComposition true; }` 的气相组分质量分数 `gY_k` 随气相质量通量 `gmflux` 上风输运（内容 `mG·Y_k` 夹 `[0, mG_new]`、气相组分账与气相质量账闭合），t=0 由区感知初始组成摩尔→质量种子，`compositionStep` 换算回摩尔分数写入 `compY_` 使 `p=PR(rG,T,y_tracer)`；`verify.twoFluidGasComposition` 181 项。
4. 分布进料源项：在 `feed{}` 现有显式注入外增加可选动量源与能量源（按段长/面积分摊），并校验源项与总质量/能量账一致；默认不加源逐字节不变。
   **进展**：§5.551 FEEDSRC 已交付——`feed{}` 新增 `liquidVelocity`/`gasVelocity`/`temperature`：按窗口段长/面积分摊的动量源 `Fmom=Σ[rhoL sL dx uL_inj + sG uG_inj]`（与 `dpDrive` 同号进入残差及静态保持/Newton 尺度）与能量源导纳 `kFeed_i=area(cL rhoL dx sL + cG sG)`（`rhs=kFeed·T_inj`），`verify.twoFluidFeedSource` 28 项（压力平移等价 0 差、动量残差 1.86e-12、温度闭式 7.54e-10 K、10 条拒收）。
5. **验收锚（建议 `verify.twoFluidTransientFluidZones`）**：两区不同 PVT/组成瞬态，界面混合后总摩尔/质量守恒；源项开关对照；默认删键逐字节孪生；多组拒收（缺区、重叠区、非法 PVT 路径等）。
   **进展**：§5.549 已交付 `verify.twoFluidTransientFluidZones` 335 项（A 区映射/迎风混合/组分账/滞后 PR 关系/`composition.zones{}` 孪生；B 逐区耦合/滞后路由与 t=0 17.131 kPa 差异对照；C 反向覆盖逐段等价逐字节；D 36 条拒收）；§5.550 已交付 `verify.twoFluidGasComposition` 181 项（A 示踪内容递推 2.25e-14、组分账 2.34e-12、`p=PR(rG,T,y)` 2.62e-12 与无示踪孪生压力差 267.9 kPa；B 删键孪生与 5.549 caseTwin 去声明行逐字节相同；C 理想气被动臂；D 6 条拒收）；§5.551 已交付 `verify.twoFluidFeedSource` 28 项（A 动量源=入口压平移逐帧 0 差/零速度孪生逐字节；B 气液动量残差 1.86e-12 回放与去项对照；C 进料温度闭式 7.54e-10 K 与无温度孪生；D 10 条拒收）；§5.552 已交付 `verify.twoFluidZonePvtTable` 748 项（A 混合两区 t=0 反演/插值/组成映射 2333333.3333333335 vs 2e6 Pa 差 333.33 kPa；B 11 帧守恒回放 α 0 差、mG 1.92e-12、p 反演 0 差、动量残差 1.07e-5 Pa vs 常量表 1.03e5 Pa；C 表端夹持 1e6/8e6 密封静态；D 去表孪生理想气 3e6 与轨迹分叉；E 26 条拒收）；三相瞬态待后续增量。
6. 文档同步。

**风险/边界**：三相瞬态与全组分热力学的边界（现有 `threePhaseConservation` 是三体积守恒而非完整三相闪蒸）需在文档如实区分，避免重复宣称。

---

### P0-3 Fluent 可压与高马赫收尾
**目标**：闭合「跨音速稳态加速、一般真实气体输运、可压多相/反应流」三项。

**现状**：§5.479 隐式可压/耦合首批、§5.480–§5.490 隐式开边界/LU-SGS/原生 GMRES+ILU；§5.447 纯组分 PR + HLLC 去 γ 化；§5.495 高阶空间格式；§5.553 已补跨音速稳态加速（`steady{}` 伪时间局部/全局时间步 + CFL 自适应）与准一维喷管 `nozzle{}`（解析等熵锚 80 项）；§5.554 已补多组分 PR 混合物（声明组成/cp/kij + Mathias-Copeman/Twu α 含解析二阶导）、温度/压力相关输运（LBC 黏度 + Prandtl/Eucken/modified-Eucken/Stiel-Thodos 导热逐格系数）与 pvt::phFlash (p,h) 探针路由（`verify.realGasTransport` 194 项）；§5.555 已补可压多组分/单步反应流 opt-in（`mixture{}` 逐组分 idealGas/PR HEM + `reaction{}` 单步 Arrhenius + slab/circle 初始区，`verify.compressibleMultiphase` 897 项）。缺：3D VOF/Euler-Euler 多相与相变、多步/湍流燃烧、二维/三维翼型跨音速验证；混合物场推进仅显式 Euler/RK2、仍为均相单压单温且无组分扩散，phFlash 仅声明式探针不驱动场。

**代码落点**：`src/3d/apps/compressibleApp.cpp`、`src/3d/apps/RealGasEos.h`、`src/3d/src/solvers/`、`src/3d/include/cf/fvm/`、`src/3d/src/discrete/`（线性求解器复用）。

**执行步骤**：
1. **跨音速稳态加速**：在隐式可压/耦合求解器上接伪时间推进/局部时间步与 CFL 自适应（复用 Newton–Krylov + LU-SGS/GMRES），对跨音速喷管/翼型类算例给出残差收敛与迭代次数对照；`time`/`steady` 控制项走 opt-in。
    **进展**：§5.553 已交付——`compressibleApp.cpp` 新增 `steady{}`（十键必给拒缺省/未知键、与 `time{}` 互斥、强制 `implicit{}`、与 `viscous/heatFlux` 互斥、`cflMax ≤ implicit maxCfl`）以 `R(U)=(U−U^n)/dt_i−L(U)=0` 复用 Newton–GMRES（局部 `dt_i=cfl/rate_i` 或全局 `dt=cfl/maxRate`，特征边界分支冻结+重解，对角/LU-SGS 均消费有效几何），更新范数 `||w||₂/√(5N) ≤ residualTol` 停，失败按 `cflBackoff` 原地重试、成功按 `cflGrowth` 封顶；`nozzle{}` 分区线性面积表把准一维 Euler 的 `A(x_f)` 面通量、`A(x_c)dx` 体积与 `p(A_R−A_L)` 源接进同一算子；`verify.compressibleTransonic` 80 项（跨音速喷管解析面积-马赫锚、local vs global 同不动点且 78/124 迭代、恒定 cfl 300 次 1.89e-5 vs 自适应 78 次 1e-8、40→80 格误差减半、steady+lusgs 66 次、既有隐式 Sod 不变、19 条拒收）。未做：二维/翼型跨音速与黏性稳态。
2. **真实气体输运**：PR 混合物（多组分 kij + `phFlash` 路由）、Mathias-Copeman/Twu α 臂（补解析二阶导）、温度/压力相关黏度与导热（来源二源核实）；边界由 `eos{}`/`transport{}` 声明。
    **进展**：§5.554 已交付——pvt 新增 `prAlphaSecondDerivative`（PR κ / Mathias-Copeman / Twu 三臂闭式二阶导，前两输出与 `prAlphaDerivative` 同式逐位一致）与 `mixtureATemperatureDerivatives`（vdW one-fluid `aMix/daMixDT/d2aMixDT2/bMix`）；app 侧 `PengRobinsonMixtureEos`（`eos{ type pengRobinsonMixture; composition{…}; cp{…}; kij{ a.b kij; }; alpha{…}; }`，内置 pvt 组分表按名、常量 kij、逐组分理想气 cp 与可选 MC/Twu α 覆盖）与纯 `PengRobinsonEos` 可选 `alpha{}` 臂；顶层 `transport{}` 声明 `viscosity{ model lbc; }` 与 `conductivity{ model prandtl; Pr; | eucken; | modifiedEucken; | stielThodos; c; m; }`，绑定 `PengRobinsonMixtureEos::thermoState(rho,p)` 逐格求 μ/κ，kernel 新增 `Field<scalar>` 系数核（owner 格取值，非正/非有限拒收），VTU 写 `mu`/`kappa` 场；`thermoProbe{}`（p/h/Tmin/Tmax/referenceT 必给）把声明的混合物经 `pvt::phFlash` 路由并记录 `compressible thermoProbe: phFlash …`。未做：两相/闪蒸驱动 3D 场推进（phFlash 仅探针）、场级组分输运与反应、黏性稳态（steady 仍拒输运）。
3. **可压多相/反应流**：让 VOF/Euler-Euler/燃烧消耗 `EosModel`/PR（至少可压 VOF 与单步反应）；给出可压气泡/激波-界面/反应激波算例，默认理想气体路径逐字节不变。
    **进展**：§5.555 已交付——新增 `src/3d/apps/CompositionEos.h`（app 侧 `CompositionMixture`：逐组分 idealGas/pengRobinson EOS、全理想闭式 HEM、含 PR 的 (T,p) 阻尼 2×2 Newton 与等熵中心差分声速、单步 Arrhenius 速率与 `fromCase` 严格声明校验）；`compressibleApp.cpp` 的 `mixture{}` 守恒 `specMass[k]` 随 HLLC 质量通量迎风（RK2 两 stage 携带）、`reaction{}` 源与 `E+q m_fuel` 不变量、`initial{ regions{ slab|circle } }`、日志 `mixture t …` 与 VTU `T/c/Y_*`，旧单气路径逐字节不变；9 个 deck（双气激波/PR 孪生/混合 HEM/点火/CJ 反应激波/slab/2D 气泡/旧 Sod）+ 41 条拒收，`verify.compressibleMultiphase` 897 项（在册测试 515→516）。（`src/3d/apps/CompositionEos.h`、`src/3d/apps/compressibleApp.cpp`、`tests/check_compressible_multiphase.py`、`tests/cases/compressibleMultiphase/`、`tests/CMakeLists.txt`）
4. **验收锚（建议 `verify.compressibleTransonic`、`verify.realGasTransport`、`verify.compressibleMultiphase`）**：解析/文献参考解、守恒、默认孪生、拒收列表；`verify.realGasShockTube` 等既有锚不退化。
    **进展**：`verify.compressibleTransonic` 已交付 80 项（解析面积-马赫反演/壅塞流/总压独立 Python 推导、局部/全局/恒定 CFL 三对照、网格加密一阶、steady+lusgs、既有 `compressibleImplicitSod` 时间臂不变、19 条拒收）；`verify.realGasTransport` 已交付 194 项（独立 Python 重推混合物 T/c 7.0e-12、LBC/Eucken μ/κ 8.6e-12、α/a_mix 二阶导有限差分自证、纯 CO2 MC/Twu 跨 Tc、5 输运模型变体、EOS-only 孪生无黏守恒、phFlash 对独立焓二分、27 条拒收）；`verify.compressibleMultiphase` 已交付 897 项（独立 Python 重推两气精确 Riemann、PR 孪生 1.5e-9/4e-7、混合 HEM v 7.45e-12/T,p 7.43e-12/c 3.75e-10、点火对独立 RK4 3.44e-6 且 dt 减半比 4.0、CJ D_CJ 1818.91 m/s 对前沿 1847.51 m/s +1.57%、slab 几何指示、2D 气泡 n_in 448/质心 0.22→0.268/rms 0.02814→0.02995/432 混合格、旧 Sod 无额外场、41 条拒收）。
5. 文档同步（GAP_AUDIT 的「可压与高马赫」行更新）。

**风险/边界**：强激波/跨音速下 Newton 全局化与正性保护；混合物 PR 与输运性质数据可得性；不能把「批算可跑」冒充加速，需给同机对照。

---

## 3. P1 任务卡

### P1-1 管网组分与多流体区（网络侧残余）
**目标**：跨区组成混合与分区界面追踪、`liveFlash` 逐管区、管内存留/瞬态组分输运与稳态网络全组分闪蒸耦合。
**落点**：`src/1d/src/network.cpp`、`src/1d/src/transient.cpp`、`src/1d/src/twoFluid.cpp`、`src/pvt`。
**步骤**：扩展 `fluidZones{}`/`composition{}` 至瞬态与网络节点混合；逐管 `liveFlash` 区；增加管内组分存留（一维对流）与稳态逐管全组分闪蒸（PR phFlash）；验收：多区网络质量/摩尔守恒、分区界面追踪、默认孪生 + 拒收。
**进展**：§5.556 NETLIVEFLASH 已交付「`liveFlash` 逐管区」——`compositionTracking{}` 在 `fluid pvt compositional{ liveFlash true; }` 下为每个混合组成管段挂自有 live-flash 状态并逐站运行 PR `tpFlash`+LBC+WK（`buildCompositionZoneFluid` 不再拒收；`verify.networkCompositionLiveFlash` 260 项/10 拒收，独立重推 48 站点 ≤2.3e-14、J1 摩尔混合 4.5e-14、生成表孪生对照、旧 tracking 199 项/15 拒收）；§5.557 PVTZONELF 已交付 `fluidZones{}` 静态多 PVT 文件区接受 `liveFlash true` 区文件（该区自有组成/T 逐站 PR `tpFlash`+LBC+可选 WK σ、不生成 rho/mu 表，增 `fluidZoneLiveFlash <zone> path tpFlash` 与 `flashStation`/`sigmaOutlet`；`verify.networkFluidZoneLiveFlash` 192 项/14 拒收，旧 `verify.networkFluidZones` 94 项/13 拒收）；仍缺 `fluidZones{}` 与 `compositionTracking{}` 组合、跨区组成混合与界面追踪、管内存留/瞬态组分输运与 p,H 全组分闪蒸。
**进展（§5.655，ZONETRACK）**：P1-1 瞬态多流体区诊断子项已交付：顶层 `zoneTracking { threshold; }` 逐格以 `|compZ−compZInitial|` 计算 `mixMean/mixMax`、按 `alpha·area·dx`/`gasMass·dx` 汇总整管与逐区液/气库存，并取首个 `mix>threshold` 的格心 `(i+0.5)dx` 作为区前缘；`twoFluidApp` 的 `emit` 输出 `zoneTracking` 行与逐区 `liq/gas/front`。`verify.zoneTracking` 9 项/0 失败/2 拒收（101 帧末 `mixMean=0.2, mixMax=0.4, liqInv=0.09817477, gasInv=40000, front=5`；坏 threshold/无 zones 拒收）；无 `zoneTracking{}` 输出逐字节不变。边界：诊断读数和一阶前缘，不是独立界面输运标量；管内存留为整管/初始区累计。
**依赖**：与 P0-2 共享 PVT 区路由，可复用其解析层。

### P1-2 OLGA 传热与相变
**目标**：流型图判据/转换、界面波与液滴夹带、Rohsenow/Nusselt 沸腾冷凝 HTC、相变体积源进压力连续性、随压力变化 Tsat、多组分相变热力学。
**落点**：`src/1d/src/twoFluid.cpp`（`thermal{}`/`htc`/`phaseThermal`）、`src/pvt`。
**步骤**：① 流型判据/转换图（Taitel-Dukler/Barnea 等公开图，二源核实）驱动 `htc pattern`；② 界面波/液滴夹带耦合既有 `entrainedFraction` 场；③ Rohsenow（沸腾）/Nusselt（膜状冷凝）HTC 作为 `htc{}` 新枚举，默认 `mixed` 不变；④ 相变体积源写入连续性（压力方程）；⑤ `Tsat(p)` 由饱和曲线/PR 饱和压力求根；⑥ 多组分相变走 §5.517 闪蒸路由。
**验收**：Nu/Rohsenow 解析锚、压力依赖 Tsat 锚、相变质量/能量守恒、默认孪生与拒收。

**进展**：§5.562 HTCPHASE 已交付 ③ 的膜系数枚举部分——`thermal htc{}` 新增 `pattern boiling`（Rohsenow 核态沸腾，`q''=mu_l h_fg sqrt(g Δρ/σ)[c_l ΔT/(C_sf h_fg Pr^n)]^3`，`h=alpha h_b+(1−alpha) h_G`）与 `pattern condensation`（Nusselt 水平管膜状冷凝，`h_fg'=h_fg+0.68 c_l ΔT`，`h=(1−alpha) h_c+alpha h_L`），ΔT 为声明输入（`wallSuperheat`/`subcooling`）；checker 逐格重推 ≤1.3e-12、温度/qWall 重放 ≤1.0e-11、8→16 K 沸腾部分 ×4.000000、过冷度孪生 0.88–0.93、alpha=0/1 与 mixed 一致、`enabled no` 惰性、17 拒收（`verify.twoFluidHtcPhase` 110 项，在册 507→508）。§5.563 TSATPRES 已交付 ⑤ 的压力依赖 Tsat：`phaseThermal{ saturationCurve{ pressure; temperature; } }` 按单压力剖面 `nodePressure()` 格心均值做分段线性 `Tsat(p)`（表外两端 clamp），壁面沸腾/冷凝判据与 `gam/qpc` 随之逐格变化（静压柱 2 格冷凝 3 格沸腾，重放 ≤1e-9；平移曲线/双向 clamp/平曲线孪生；`verify.twoFluidTsatCurve` 33 项/11 拒收，在册 508→509）。§5.564 ENTRAINWAVE 已交付 ② 界面波/液滴夹带耦合既有 `entrainedFraction` 场：`entrainment{}` 新增 `law ishiiMishima`（`E_eq = tanh(7.25e-7 We^1.25 Re_L^0.25)`，`We = ρG jG² D/σ`、`Re_L = ρL jL D/μ_L`）与 Kelvin-Helmholtz 起波门 `waveInception`（相对速度需超过 `U_KH = (4 g σ Δρ/ρG²)^{1/4}`），Godunov 液滴输运 + 隐式松弛 21 帧逐格重放 ≤1e-9（门开臂 E_eq 0.426671、末帧 entr 0.041017→0.072728；slip 0.3 门关臂衰减到 0.042259；门开孪生与 `law linear` 缺省逐行相同），9 条拒收（`verify.twoFluidEntrainWave` 44 项，在册 509→510）。§5.565 PHASEVOL 已交付 ④ 壁面相变体积源进压力方程：`thermal{ phaseThermal{ volumeSource true; } }` 与线性 `acoustics{}`（声明常量 `soundSpeed`；`acoustics enable true` 波速门放宽为 `gasR>0` 或声明 `soundSpeed`）配合，把壁面沸腾/冷凝质量流 `gam` 折成体积源 `qV = (gam/dx)(1/ρG − 1/ρL)`、压力源 `S_p = ρ_mix a² qV`（Pa/s）写进线性声学连续性方程（显式 leapfrog 与隐式中点 Helmholtz 同源）；密封沸腾臂 pA 100000→105937.613294 Pa、冷凝臂 100000→96928.214432 Pa，逐帧重放 ≤1e-9，删源孪生逐字节且 pA 恒 100000，7 条拒收（`verify.twoFluidPhaseVolume` 36 项，在册 510→511）。§5.566 TSATEOS 已交付 ⑤ 的 PR 饱和求根口径：`phaseThermal{ saturationEos{ criticalTemperature; criticalPressure; acentricFactor; } }` 与常值/`saturationCurve` 三选一，每格用 `cf::pvt::pureVaporPressure`（`lnφ_L = lnφ_V`）对 `p_sat(T)=p_cell` 反解 Tsat（与 TSATPRES 同取 `nodePressure()` 格心均值；需 fixedPressure 锚；`p≥Pc` 运行期拒收）；水样 PR `p_sat(373.15 K)=96461.158 Pa`、CO2 `p_sat(273.15 K)=3.477283 MPa` 双锚，静柱格心 Tsat `474.312883…473.716045 K`（格 0,1 冷凝 / 2–4 沸腾）、`gam/qpc/alpha` 逐帧重放 ≤2.1e-10，边界 +0.3 MPa 后五格全冷凝且格 4 翻转，10 条拒收（`verify.twoFluidTsatEos` 34 项，在册 511→512）。§5.567 HTCREG 已交付 ① 流型图判据驱动 htc 选择：`thermal htc{}` 新增 `pattern map`，每步每格用既有 Mukherjee & Brill (1983) 流型图（`mukherjeeBrillPattern`）从本地 `vsl/vsg`/物性/倾角与必填 `surfaceTension` 选膜律（MB 0 分层→stratified、1 环状→annular、2 段塞/3 泡状→mixed），app 新增 `htcMap <i> regime .. pattern ..` 逐格报告；四臂（vsl 0.005/0.1、0.5/5、0.05/15、0.21/0.24，α 0.5 均匀）`htc` 分别为 20.7242958752 / 2094.57181108 / 33.5946615389 / 873.93318096，checker 独立复算 MB 与膜律重放 <1e-8、固定膜律孪生逐 token 相同、`enabled no` 逐字节惰性、10 条拒收（`verify.twoFluidHtcMap` 174 项，在册 512→513）。§5.568 PHASEFLASH 已交付 ⑥ 多组分相变走 §5.517 闪蒸路由：`phaseThermal` 新增 `saturationFlash true`（要求 `composition{ eos pengRobinson; }` + `fixedPressure` 锚，与三选一饱和口径互斥），每步每格用 `cf::pvt::tpFlash` 在格心压力下二分泡点/露点（括号取各组分 PR 纯组分饱和温度，收敛 1e-7 K），壁面 Tw>T_bubble 沸腾、Tw<T_dew 冷凝，app 新增 `satFlash <i> bubble .. dew ..` 逐格报告；2 MPa 50/50 甲烷/丙烷实测 T_bubble 186.69632076 K / T_dew 294.63596367 K，沸腾臂 gam +17.3304→+17.2554、冷凝臂 −11.6424→−11.608，重放 <1e-8，固定 250 K 孪生不同、`saturationFlash false` 逐字节等价、8 拒收（`verify.twoFluidPhaseFlash` 184 项，在册 513→514）。**P1-2 六子项全部完成。**

### P1-3 地面设施与站场容器内件
**目标**：湿气压缩物性修正、聚结板/叶片式内件与聚结动力学；站场容器内件（分离效率、液滴夹带、闪蒸）。
**落点**：`src/1d/src/compressor.cpp`、`surfaceFacilities.cpp`、`demister.cpp`、`separator.cpp`、`transient.cpp`（`station{}`）。
**步骤**：① 湿气压缩修正按公开标准/文献二源核实后落 opt-in；② 聚结内件若无法二源核实则按纪律只登记边界（不伪造成交付），可先做已可核实的压降/效率；③ `station{}` 增可选内件：分离效率曲线、出口带液率、闪蒸气量，进 17 位 `station` 行扩展；④ 验收：与文献/闭式对照、质量守恒、默认孪生+拒收。

**进展（§5.611，DEMISTER）**：P1-3 ③ 已交付 `chflow-3d-demister` 惯性除雾分级效率 `η=St^s/(St^s+St50^s)` 与动压尺度；`verify.demisterGrade` 33 项/17 拒收（基例 `St=0.666666666667, eta=0.835051546392`）。边界：单一惯性碰撞点元，不含丝网压降/聚并二次夹带或 `station{}` 接入；① 湿气压缩修正、② 聚结内件与 ④ 站场内件接线未动。

**进展（§5.616，WETGAS）**：P1-3 ① 湿气压缩修正子项已交付 `chflow-3d-wet-gas-compression`（气液质量合成、混合密度/干度/液体积分数、等温气功+液增压功+效率）；`verify.wetGasCompression` 35 项/21 拒收（基例 `rhoMix=12.9353233831, gasQuality=0.615384615385, gasPower=2141057.81747, liquidPower=2666.66666667, totalPower=2143724.48413`；干气退化、压比/效率单调、液功率密度不变、21 拒收）。边界：等温理想气体+不可压液相集总功率点元，不含 REAL 物性/闪蒸、多变指数或夹带因子；② 聚结内件、④ 站场内件接线未动。
**进展（§5.635，ERGUNBED）**：P1-3 ② 聚结内件首增量已交付 `chflow-3d-ergun-bed`（Ergun 黏性+惯性床层压降、Δp、Re 与黏性占比）；`verify.ergunBed` 52 项/16 拒收（基例 `viscous=84375, inertial=131250, gradient=215625, pressureDrop=107812.5, reynolds=80`；各参数标度、独立复算、16 拒收）。边界：均质球形颗粒填充床定常点元，不含聚结板几何/丝网压降或 station 接线；P1-3 ④ 未动。

**进展（§5.609，WELLINDEX）**：P1-6 ① 已交付 `chflow-3d-well-index`：`wellIndex{ kx; ky; dx; dy; dz; rw; [skin 0;] }` 按 Peaceman 各向异性 `r0` 公式与 `WI=2π√(kxky)dz/[ln(r0/rw)+skin]` 输出 `r0/kEff/kh/denom/WI`；`verify.wellIndex` 34 项/17 拒收（基例 `r0=20.10461528, WI=4.33059220015e-12`；各向同性 0.28dx/√2、k/dz 缩放、各向异性交换不变、skin/rw 单调、17 拒收）。边界：单直井中心块稳态，不含井储/摩阻/非中心井/多井干扰；P1-6 其余（相对渗透率/毛管/水锥、分段压裂、网格多井耦合、历史拟合）未动。

**进展（§5.641，SEPGRADE）**：P1-3 ④ 站场容器内件首增量已交付 `chflow-3d-sep-grade`（logistic 分级效率曲线 + PSD 加权总效率/出口带液率/临界粒径 0.5 锚）；`verify.sepGrade` 76 项/23 拒收（基例 `overall=0.41, carryover=0.59, outletLoading=59, meanDiameter=9.5`；尖锐度/切割粒径/单分散/负荷缩放/极值/23 拒收）。边界：零维 PSD 曲线点元，不含聚并破碎、内件几何流场、闪蒸气量或 `station{}` 接线；P1-3 ④ 其余及 ③ 接线未动。

### P1-4 流动保障机理深度
**目标**：硫酸盐（重晶石/石膏）动力学结垢、H2S/NORSOK 腐蚀与流型修正、沥青质全组分沉积、冲刷 3D/弯头侵蚀。
**落点**：`src/1d/src/twoFluid.cpp`（`scale{}`/`corrosionRate`/`asphalteneFraction`/`sandFraction`）、`src/1d/src/network.cpp`、`src/3d/src/dpm`（弯头侵蚀）。
**步骤**：① 硫酸盐动力学（经典速率式+Ksp(T)+活度，二源核实）扩 `scale{ model ... }`；② H2S/NORSOK 腐蚀模型与流型修正（对照 de Waard 既有路径）；③ 沥青质全组分沉积（组成依赖，接闪蒸/扩散-沉积）；④ 弯头/3D 侵蚀（DPM 颗粒侵角模型或 1D 弯头经验式，二源核实）。
**验收**：发表动力学锚/极限退化、守恒、默认孪生、拒收列表。
**进展**：§5.578 DPMECRC 已交付 ④ 弯头/3D 侵蚀的 DPM 侵角模型首增量：`wallInteraction.erosion{ model eCrc; hardness BH; shapeFactor Fs; [coefficient C; exponent n;] }` 按 `θ=atan2(v_N,√(V_p²−v_N²))` 与 E/CRC 五阶 `F(θ)=5.40θ−10.11θ²+10.93θ³−6.33θ⁴+1.42θ⁵` 计算 `yield=C·BH^(−0.59)·Fs·V_p^n·F(θ)`（`C` 缺省 2.17e-7、`n` 缺省 2.41），默认 `normal` 路径与 impact 日志逐字不变；`verify.dpmECrc` 204 项/11 拒收（base 掠射角 `θ=1.3734 rad`/`eroded=8.46518400097e-11`，硬度/形状/C-n/掠射/正碰/legacy 孪生），在册 522→523。边界：轴对齐平面单次撞击、常 BH/Fs、无弯头几何/颗粒-颗粒/DEM、侵蚀量不回灌连续相；①–③ 未动。
**进展（§5.617，SULFATE）**：P1-4 ① 硫酸盐动力学结垢已交付 `chflow-3d-sulfate-scale`（van't Hoff Ksp + 活度积 IAP/Ω/SI + 过饱和速率 `k(Ω−1)^n`）；`verify.sulfateScale` 27 项/16 拒收（基例 `omega=9.09090909091, SI=0.958607314842, rate=8.09090909091e-10`；欠饱和/平衡零速率、升温 Ksp↑、order/k 标度、16 拒收）。边界：单点 Ksp/活度积核，不含活度系数/多矿物竞争/沉积层或 1D `scale{}` 接入；② H2S/NORSOK、③ 沥青质未动。

### P1-5 统一/三相机理多相模型
**目标**：在 OLGAS-steady 公开骨架与 TUFFP-steady 基础上补统一模型闭合与三相闭合关系。
**落点**：`src/1d/include/cf/1d/BeggsBrill.h`、`src/1d/src/beggsBrill.cpp`、`network.cpp` 关联式枚举、`src/1d/src/xiaoHorizontal.cpp` 等。
**步骤**：① 统一流型图与持液率/压降闭合骨架（明确哪些是公开机理、哪些是边界）；② 三相（油-水-气）闭合：含水率→混合黏度/密度/界面张力与油水滑移；③ 提供 `correlation` 新枚举/variant 并在 GUI/解析器同步；④ 验收：极限（WC=0/1 退化到两相）、单调性、守恒与外部/自洽锚；不能取得外部实验数据时如实记录（沿用 §9.6 口径）。

**进展（§5.612，THREEPHASE）**：P1-5 ② 已交付 `chflow-3d-three-phase` 油水气含水率物性闭合（液相/混合密度、Arrhenius 黏度、表/界面张力加权）；`verify.threePhaseClosure` 40 项/26 拒收（基例 `rhoL=895, muL=0.0030851693136, rhoMix=718, muMix=0.00106326484332`；wc=0/1、fg=1 退化、单调与 26 拒收）。边界：加权物性点元，不含油水滑移/乳状液黏度、统一流型图与求解器关联式枚举；①③④ 未动。
**风险**：数据可得性有限，优先做能二源核实/可单调验证的部分。

### P1-6 复杂井筒、完井与储层耦合
**目标**：分段压裂网络、相对渗透率/水锥、井筒-储层网格耦合、储层历史拟合。
**落点**：`src/1d/src/nodal.cpp`、`nodeAnalysis.cpp`、`network.cpp`、`historyMatch.cpp`，必要时新增 `src/1d/src/reservoir.cpp` 与头文件；3D 侧井筒耦合可复用 `src/coupling`。
**步骤**：① 储层模型：相对渗透率表、毛管压力、水锥/水体能量、Peaceman 井指数；② 分段压裂：多段井/裂缝导流能力网络（沿用多分支井 §5.157 口径）；③ 井筒-储层耦合（扩展 §5.536 单链→网格/多井）；④ 历史拟合器接入储层参数；⑤ 验收：解析/半解析锚、物质平衡、默认孪生、拒收。

**进展（§5.618，RELPERM）**：P1-6 ① 相对渗透率/毛管压力子项已交付 `chflow-3d-rel-perm`（Brooks-Corey Se/krw/kro/Pc）；`verify.brooksCorey` 29 项/20 拒收（基例 `Se=0.5, krw=0.0625, kro=0.2, Pc=8`；swirr/sor 端点、单调、nw、20 拒收）。边界：二相点元，不含三相 Stone/滞后/水锥或井筒-储层耦合；分段压裂/网格耦合/历史拟合未动。
**进展（§5.625，FRACCOND）**：P1-6 ② 分段压裂子项首增量已交付 `chflow-3d-frac-cond`（`Fcd=kf·wf/(k·xf)`、Prats 有效半径 `rWe=xf/2` 与井指数比 `ln(re/rw)/ln(re/rWe)`）；`verify.fracCond` 27 项/16 拒收（基例 `Fcd=0.1, rWe=25, piRatio=3.65526142822`；线性缩放、单调方向、16 拒收）。边界：稳态点元/无限导流等效半径，不含有限导流伪表皮、多段裂缝干扰或储层网格耦合。

### P1-7 段塞路由与瞬态段塞捕集器
**目标**：多分支网络/立管系统段塞路由；瞬态段塞捕集器（液位/联锁）。
**落点**：`src/1d/src/twoFluid.cpp`（`slugCapture{}`/`slugTrack`）、`src/1d/src/transient.cpp`（`station{}` 捕集器内件）、`network` 瞬态网络节点混合。
**步骤**：① 分支节点段塞守恒路由（体积/持液/频率传递规则）；② 立管严重段塞循环（低点捕获-上升-排放）扩展；③ 捕集器接瞬态两相流：入口段塞体积/频率驱动液位，联锁/排液阀；④ 验收：网络质量/体积守恒、段塞体积巡回、液位控制闭环与拒收。

**进展（§5.613，SLUGCATCH）**：P1-7 ③ 已交付 `chflow-3d-slug-catcher` 瞬态捕集器液位积分/超位 trip 钳制/`qOutMax` 限流；`verify.slugCatcherTank` 33 项/19 拒收（基例 `finalLevel=1.35, finalVolume=27, maxLevel=1.47, tripSteps=0`；H=1.4 trip、排空非负、dt 减半不变、19 拒收）。边界：单容器集总体积-液位核，不含多分支段塞路由、压力/气液平衡或联锁阀控制律，未接入 `transient{}`/`station{}`；① 网络分支路由、② 立管严重段塞循环未动。
**进展（§5.630，SLUGROUTE）**：P1-7 ① 分支节点路由子项已交付 `chflow-3d-slug-route`（节点持液率、总段塞率/数浓度、按 split 守恒分配 qL/qG/flow/freq）；`verify.slugRoute` 26 项/12 拒收（基例 `totalQ=10, holdup=0.3, totalFreq=0.6, slugConcentration=0.06`，出口 `(1.2,2.8,4,0.24)/(1.8,4.2,6,0.36)`，balance=0；12 拒收）。边界：集总节点守恒路由点元，不含瞬态压力波/立管严重段塞循环/网络联立；P1-7 ② 未动。

### P1-8 OLGA 流动保障双向强耦合
**目标**：流动保障模块与全组分热力学、传热、沉积/剥离双向强耦合。
**落点**：`src/1d/src/twoFluid.cpp`（wax/hydrate/asphaltene/scale/sand + thermal + composition/flashFeedback）。
**步骤**：把沉积层热阻/有效内径反馈进传热与动量；相变/溶解耦合浓度场；多模块同场求解的顺序与收敛（Picard/Newton 外层）；验收：耦合守恒、对单向解有可测移动、默认孪生、拒收。

**进展（§5.614，COUPLING）**：P1-8 多模块外层收敛子项已交付 `chflow-3d-coupling`（Aitken 动态松弛双向传热强耦合）；`verify.couplingAitken` 26 项/15 拒收（`Ts=333.259117288, Tf=306.740882712, q=16.7408827119, iters=6`，能量和守恒 `0`，eps=0 线性解析 335/305、不收敛拒收）。边界：两节点 0D 热耦合外层点元，不含 1D 沉积层/热阻/相变多模块联立求解，未接 `twoFluid{}`。

### P1-9 OLGA 数值与输出面
**目标**：全系统全隐式自适应刚性求解器（自适应时间步/误差控制）、OLGA 输出变量面补齐。
**落点**：`src/1d/src/twoFluid.cpp`、`transient.cpp`、`output_variables.json`（若在仓库内，按实际路径）、GUI 监测树（`gui/frontend/dist/workspace.js` 等）。
**步骤**：① 基于 P0-1 的余量估计做自适应 dt（嵌入式误差/步拒收，opt-in）；② 按 `output_variables.json` 缺口逐项补只读输出行（Jet pump/Global 已做一部分）；③ 验收：误差控制收敛阶、守恒、默认孪生、输出逐位不冲突。

**进展（§5.610，ADAPDT）**：P1-9 ① 自适应时间步子项已交付 `chflow-3d-adapt-dt`：`adaptiveDt{ lambda; tEnd; dtInit; dtMin; dtMax; atol; rtol; [u0;] [safety;] [maxSteps;] }` 用 Euler/Heun 嵌入式误差+PI 步长控制/拒收/限幅；`verify.adaptDt` 38 项/20 拒收（基例 `steps=518, rejected=2, relError=5.03e-6, maxErrRatio=0.81`；λ=0/+1 锚、rtol 松紧、dtMax/safety 步数、u0 缩放、20 拒收）。边界：独立 `λu` 控制器点元，未接入 1D/3D 全系统求解器或输出面；P1-9 ② 输出变量补齐未动。

### P1-10 Fluent 湍流模型残余
**目标**：v2-f、LRR/SSG RSM 变体、SAS、动态 Smagorinsky/WMLES；enhanced/scalable/y+ 自适应壁面函数与粗糙度。
**落点**：`src/3d/src/turbulence/`、`src/3d/include/cf/fvm/`、`src/3d/apps/{simpleFoamApp,pisoFoamApp,rsmApp,lesApp}.cpp`。
**步骤**：逐模型 opt-in（枚举/新块），每个模型配经典基准（槽道/后台阶/周期山等）与文献/解析对照；壁面函数族接入 `yPlus` 现有机制；验收：守恒/有界、默认孪生、拒收、基准剖面带宽。

**进展（§5.615，WALLFN）**：P1-10 壁面函数子项已交付 `chflow-3d-wall-function`（Spalding 复合壁面律二分反演 + 导数/τw 尺度/对数律参考）；`verify.wallFunctionSpalding` 20 项/8 拒收（基例 `uPlus=12.7865158114, duPlusDyPlus=0.0200278516178, tauWScale=0.426217193713`；y⁺=0.5 线性、1e4 趋近对数律、κ/B/缺省、8 拒收）。边界：零压梯度平壁点元，不含粗糙度/分离修正/可压缩壁面律，未接入求解器 `yPlus` 机制；v2-f/RSM/SAS/WMLES 未动。
**进展（§5.629，DYNSMAG）**：P1-10 动态 Smagorinsky 子项已交付 `chflow-3d-dynamic-smag`（Lilly 动态系数 Cs²/有符号 Cs，一维周期两分量场盒式测试滤波）；`verify.dynamicSmag` 27 项/10 拒收（基例 `Cs2=0.23864680816, Cs=0.488514900653, num=48.625536206, den=203.755233858`；速度缩放/平移不变、delta/testRatio 臂、反散射臂、10 拒收）。边界：1D 代数系数点元，不含 3D 张量场或 LES 求解器接线；v2-f/RSM/SAS/WMLES 未动。
**进展（§5.633，WMLES）**：P1-10 WMLES 子项已交付 `chflow-3d-wmles`（van Driest 阻尼混合长度 `min(κy(1−e^{−y+/A+}), CdesΔ)` 与 ν_t=l²|S|）；`verify.wmles` 51 项/15 拒收（基例 `y+=200, damping=0.999543676099, lRans=0.00819625814402, lLes=0.0325, branch=rans, nuT=0.000671786475633`；低/高 y+、LES 分支、标度、16 拒收）。边界：局部代数点元，不含 IDDES/DDES 屏蔽或 LES 求解器接线；v2-f/RSM/SAS 未动。
**进展（§5.636，SSG）**：P1-10 RSM/SSG 子项已交付 `chflow-3d-ssg-rsm`（3×3 SSG 压力-应变张量、五组系数、不变量与生成项）；`verify.ssgRsm` 46 项/15 拒收（基例 `sqrtB=0.256904651573, bS=0.334, prod=−0.668, trace=−1.11e-16`；各向同性/W=0/反号分解/标度/独立复算、15 拒收）。边界：张量代数点元，不含 ω/ε 方程/壁面反射/求解器接线；v2-f/SAS 未动。
**进展（§5.649，FIELDTURB）**：P1-10 场级提升子项已交付：`RansModel::create` 纳管 `lrrRsm/ssgRsm/dynamicSmagorinsky/wmles` 及别名，`FieldTurbulence` 在主求解器每步做场级更新（RSM 包装、动态 Smag Germano-Lilly `Cs²` 夹持、WMLES `min(κy(1−e^{−y⁺/A⁺}),CdesΔ)`），`RsmModel` 补 SSG 压力-应变与 `nutLimit`/`stressLimit`/线性求解词配置；20×4 通道四模型收敛到泊肃叶范围，`verify.fieldTurbulence` 14 项 + 3 拒收，在册 592→593。边界：LRR 入口应力瞬态仍有少量线性残余告警（无 NaN、最终收敛），SAS/v2-f/壁面函数反演仍为点元。
**进展（§5.652，SASV2F）**：P1-10 场级补全已交付 `SasFieldModel`/`V2fFieldModel` 与 `wallFunction` 开关：`RansModel::create` 纳管 `sas|sasSST`、`v2f|v2-f`；SAS 以 `L=sasC·κ·y` 限制 `ν_t≤L²|S|`，v2-f 求解椭圆 `f` 方程并以 `T=max(k/ε, Ct√(ν/ε))` 更新 `v2`/`ν_t`；`TurbulenceModel` 增 `wallFunction`/`sasC`/`v2fCmu/C1/C2/Ct/Cl` 解析校验并让 `computeWallLayer`/`imposeWallEquilibrium` 受开关控制。20×4 通道 `sas U=0.110104, v2f U=0.110086, kOmegaSST+wallFunction false U=0.110105`，`verify.fieldTurbulence` 22 项/0 失败/6 拒收。边界：`kEpsilon+wallFunction false` 粗网格发散仅登记；SAS/v2-f 只做通道锚，未做后台阶/周期山文献网格收敛认证。

### P1-11 Fluent 多相残余
**目标**：VOF 可压/VOF-DPM 耦合/膜-相变交换/沸腾成核；Euler-Euler 湍流扩散/多相湍流耦合/PBM 在线耦合/界面锐化；DPM 多组分传质/燃烧/破碎聚并/碰壁侵蚀沉积/颗粒辐射/DEM/VOF↔DPM 杂交。
**落点**：`src/3d/src/multiphase/`（`EulerEuler`、`Plic.h`）、`src/3d/src/dpm/`、`src/3d/include/cf/fvm/Dpm.h`、`src/3d/apps/{vofApp,eulerEulerApp,dpmApp,mixturePbmApp,qmomApp}.cpp`。
**步骤**：按子项拆小包（每包一个 opt-in 键 + 一个 checker）：先 interface sharpening（T18 已确认两侧均无压缩项）与 PBM 在线耦合；再做可压 VOF 与 VOF-DPM 耦合；DPM 逐步补传质/碰壁/辐射/DEM；每包验证质量/动量守恒与默认孪生。
**风险**：工作量大，需严格切片，禁止一次大改。
**进展（§5.619，VOFCOMP）**：P1-11 可压 VOF 子项已交付 `chflow-3d-vof-comp`（Wood 均相混合密度/压缩性/体积模量/声速）；`verify.vofCompressible` 25 项/15 拒收（基例 `rhoMix=500.6, soundSpeed=23.5410247305, bulkModulus=277422.430588`；α=0/1 纯相极限、单调、cG 标度、Wood 恒等、15 拒收）。边界：点元声速闭式，不含可压 VOF 求解器推进/相界传质；VOF-DPM/EE 湍流扩散/PBM 在线/DPM 多组分/破碎聚并/DEM 未动。
**进展（§5.558，FL4）**：Euler-Euler 界面锐化与大小泡双群已交付（`interfaceSharpening{ cAlpha; }` 显式 Weller/Zalesak 压缩通量；`fields{ alphaProfile{} }` tanh 解析初值；`sizeGroups{}` 两组数密度随气相通量输运 + 逐格显式破碎/聚并限幅 + 按群 Schiller-Naumann 曳力；`solvePhaseMomentum` 缺失相冻结行；checkpoint 携带 `sizeGroups` meta 与 `nSmall/nLarge`；`verify.eulerEulerInterface` 93 项/16 拒收，在册测试 518→519）；P1-11 其余项（可压 VOF、VOF-DPM 耦合、膜-相变、沸腾成核、EE 湍流扩散/多相湍流、PBM 在线耦合、DPM 多组分/破碎聚并/辐射/DEM）未动。
**进展（§5.571，DPMRAD）**：P1-11 颗粒辐射子项已交付：`dpm{ heatTransfer{ radiation{ emissivity; ambientT; } } }` 灰体净交换 `Qrad=εσA(Tamb⁴−Tp⁴)`，总 `Qdot=conv+Qrad`，温度推进改为隐式 Euler 有界二分根（`evaporation` 到 `Tsat` 后 `mDot=max(0,hA(Tg−Tsat)+Qrad(Tsat))/L`）；默认无辐射 deck 仍走 5.500 闭式指数。`verify.dpmRadiation` 1343 项/10 拒收（辐射升温 trace 492.156973202 K vs 无辐射 300 K；蒸发结束 0.0019 s vs 0.0022 s），在册 515→516。P1-11 仍余可压 VOF、VOF-DPM 耦合、沸腾成核、EE 湍流扩散/多相湍流、PBM 在线耦合、DPM 多组分/破碎聚并/碰壁/DEM。
**进展（§5.572，FILMEVAP）**：P1-11 膜-相变子项已交付独立液膜定热流蒸发：`film{ evaporation{ heatFlux; latentHeat; } }` 在 5.499 守恒扫掠后按 `m=q/L` 扣减湿面厚度（`min(δ,dt q/(ρL))`），干面停止蒸发；日志增配置/逐步 `evapVol/evapMass/cumMass/balanceErr/dryFaces` 与 summary。`verify.vofFilmEvap` 129 项/10 拒收（静止 16 面精确干涸 `evapVol=1e-5/evapMass=0.01`，排水带 4 步 `balanceErr≤2.3e-16`、`evapVol=6.25823435043e-7`），原 `verify.vofPhaseChange` 绿，在册 516→517。边界：独立液膜无气相耦合、无膜内温度场；P1-11 仍余可压 VOF、VOF-DPM、沸腾成核、EE 湍流扩散/多相湍流、PBM 在线耦合、DPM 多组分/破碎聚并/DEM。
**进展（§5.573，DPMWALL）**：P1-11 碰壁侵蚀沉积子项已交付：`dpm{ wallInteraction{ restitution; criticalVelocity; erosion{ coefficient; exponent; } } }`，`v_N=max(0,−u·n_in)`，`v_N<vc` 沉积、否则 `yield=C v_N^n` 扣减 `min(m,m·yield)`、`e>0` 法向反射继续积分、`e=0` 粘壁、质量归零记 `DpmStatus::eroded`；日志增 wall impact/end/summary 行，默认无块仍走原碰撞即停路径。`verify.dpmWall` 84 项/13 拒收（base 3 冲击质量链与 yield 重放，全额侵蚀孪生 status eroded、零恢复 stick 孪生、legacy 无 wall 行；`eroded` 单独计数不落 expired），在册 517→518；原 dpmChannel/dpmTwoWay/dpmHeat/dpmRadiation 全绿。边界：解析轴对齐平面、无切向摩擦/壁膜/颗粒-颗粒/DEM，沉积只计数、侵蚀质量未反馈连续相。P1-11 仍余可压 VOF、VOF-DPM 耦合、沸腾成核、EE 多相湍流、PBM 在线耦合、DPM 多组分/破碎聚并/DEM。
**进展（§5.574，EETURB）**：P1-11 EE 湍流扩散子项已交付：`turbulentDispersion{ model diffusion; turbulentViscosity ν_t; schmidtNumber σ_t; coefficient C_TD; }` 以梯度扩散力 `F_G=−C_TD ρ_L (ν_t/σ_t)∇α_G`、`F_L=−F_G` 显式进入两相动量响应，共享 `fvc::grad(alphaG)` 与步初场；`verify.eulerEulerTurbDisp` 75 项/12 拒收（首步闭式重推 UGx −1.0788e-5/ULx 4.6604e-6、剖面扩散平滑、系数/ν_t/1/σ_t 三线性 ×2、反向梯度反号、零系数与缺省/`model none` 孪生），原 eulerEuler3d/Forces/Wall/Thermal/Interface 全绿，在册 518→519。边界：梯度扩散单代数力、无 k/ε 两相湍流输运与气泡诱导湍流；`ν_t` 为声明常量而非由湍流模型解出；仅作用分散气相/连续液相约定。P1-11 仍余可压 VOF、VOF-DPM 耦合、沸腾成核、EE 多相湍流耦合、DPM 多组分/破碎聚并/DEM。
**进展（§5.575，PBMEE）**：P1-11 在线 PBM 子项已交付：`sizeGroups{ pbm{ nucleationRate J; diffusivity D; coalescenceKernel none|constant|turbulent; kernelCoefficient C; dissipation eps; } }` 在热相变后按 扩散→成核→碰并 顺序接入 EE 逐步群输运——成核 `dn=dt J` 受 `(1−αG)/vS` 限幅并入 small 群，同步 `αG += dn vS`、气液质量源与压力体积源；碰并核`Kc=C` 或 `Kc=C ε^(1/3)(dS+dL)^(7/3)` 沿用 5.558 体积守恒配对限幅；群扩散为显式内面 Fick 守恒通量；日志/报告仅 `pbm{}` 存在时追加 pbm 列。`verify.eulerEulerPbm` 102 项/12 拒收（成核+加倍+房间限幅、常值/湍流核+满限幅、扩散+2×D、组合顺序、缺席孪生），原 eulerEuler3d/Forces/Wall/Thermal/Interface/TurbDisp 全绿，在册 519→520。边界：两群离散 PBM、仅常值/Kolmogorov 碰并核、显式扩散无隐式稳定项、成核质量按气相源记账且液相随 αL=1−αG 减体积（压力体积源承载膨胀）、不改动量。P1-11 仍余可压 VOF、VOF-DPM 耦合、沸腾成核、EE 多相湍流耦合、DPM 多组分/破碎聚并/DEM。
**进展（§5.576，VOFNUC）**：P1-11 沸腾成核子项已交付：`phaseChange{ model boiling; nucleation{ wallSuperheat; contactAngle; cavityRadius; siteDensity; thermalBoundaryLayer; surfaceTension; [gravity]; } }` 与 `heatFlux` 二选一——饱和壁 Hsu 判据 `disc=1−8σTsat(1+cosθ)/(ΔTw δ_t L ρ_V)` 给出活性腔带 `[rcMin,rcMax]`，腔内腔径激活全部声明站点，按 Fritz `Dd=0.0208θ_deg√(σ/(g(ρL−ρV)))` 与 Zuber `fDd=0.59[σg(ρL−ρV)/ρL²]^(1/4)` 得 `q''=Ns(π/6)Dd³ρ_V L f`，随后沿用 5.499 壁面 `mDot=αq''A_wall/(VL)` 与限幅。`verify.vofNucleation` 2122 项/14 拒收（base `q''=360621.455593`、底壁 16 格重放、站点 ×2/超热带展宽/60° `q''=641104.809943`、带外与负判别式零流、legacy `heatFlux=5e5` 孪生），`verify.vofPhaseChange/vofFilmEvap/vofSigmaField` 绿，在册 520→521。边界：仅饱和壁、单一腔径全开全关阶跃成核（无过冷/站点密度-过热度经验式）、仅脱离潜热输运（无对流/淬冷/微液层）、不改动量/温度场。P1-11 仍余可压 VOF、VOF-DPM 耦合、EE 多相湍流耦合、DPM 多组分/破碎聚并/DEM。
**进展（§5.577，EEMTURB）**：P1-11 EE 多相湍流耦合子项首增量已交付：`turbulence{ model mixtureKEpsilon; [Cmu/C1/C2]; k0; eps0; [bubbleInduced{ coefficient; diameter; }] }` 用步初液速剪切与滑移、步前相输运后的 α_G 做局部混合 k-ε 显式源汇 ODE（`P=ν_t·2S_ijS_ij`、可选 `P_b=Cb·α_G(1−α_G)|slip|³/db`，1e-30 下限）；`turbulentDispersion{ model diffusion; fromTurbulence true; schmidtNumber; coefficient; }` 读取步初在线 `ν_t=Cμk²/ε`（首步 k0/eps0，随后上一提交值）。报告后缀 `k eps nut turbProd bubbleProd`、VTK `k/epsilon`、checkpoint 元数据 `turbulence` 与 `k/epsilon`。`verify.eulerEulerTurbulence` 203 项/18 拒收（base `k=0.011409`、`eps=0.1198096`、`nut=9.77791035943697e-5`、`P=0.009`、`Pb=1.5`；剪切×2/气泡系数×2/删气泡/删湍流/checkpoint 重启；`fromTurbulence true` 首步与常数 `nu_t` 孪生逐位一致），EE 8/8 绿，在册 521→522。边界：局部源汇 ODE（无 k/ε 对流扩散与壁面函数、无按群加权；气泡产生项为声明系数量纲闭合），显式 Euler，不改动量（仅经 TD 的 ν_t 耦合）。P1-11 仍余可压 VOF、VOF-DPM 耦合、k/ε 输运与壁面函数、DPM 多组分/破碎聚并/DEM。
**进展（§5.578，DPMECRC）**：P1-11 碰壁侵蚀子项补 E/CRC 侵角模型（同时推进 P1-4 ④）：`erosion{ model eCrc; hardness; shapeFactor; [coefficient; exponent;] }` 以 `V_p=|u|`、`θ=atan2(v_N,√(V_p²−v_N²))`、`F(θ)=5.40θ−10.11θ²+10.93θ³−6.33θ⁴+1.42θ⁵` 得 `yield=C·BH^(−0.59)·Fs·V_p^n·F(θ)`，`eroded=min(m,m·yield)` 并缩径；默认 `normal` 的 `C·v_N^n` 与旧日志逐字不变。`verify.dpmECrc` 204 项/11 拒收（base `eroded=8.46518400097e-11`、`θ=1.37340076695`、`V_p=10.1980390272`；硬度×2/形状 0.53/C-n 覆盖/掠射/正碰/legacy 孪生），`verify.dpmWall/dpmRadiation` 绿，在册 522→523。边界同 5.578（轴对齐平面、常 BH/Fs、无切向摩擦/弯头几何/DEM、侵蚀不回灌流场）。P1-11 仍余可压 VOF、VOF-DPM 耦合、k/ε 壁面函数、DPM 多组分/破碎聚并/DEM。
**进展（§5.579，EETRANS）**：P1-11 EE k/ε 输运子项首增量已交付：`turbulence{ transport true|false; [sigmaK; sigmaEps;] }` 把 k、ε 先随气相通量 `phiG` 走既有隐式迎风 M 矩阵对流，再以对流后 `ν_t=Cμk²/ε` 与面系数 `0.5(ν_t,o+ν_t,n)/σ` 显式守恒扩散，最后进入 5.577 局部源汇（源项改用输运后 `kB,εB`）；`fields{ kProfile/epsProfile }` 提供 tanh 平面初值，`transport false`/删键保持原路径；checkpoint 增 `turbulenceTransport` 元数据。`verify.eulerEulerTrans` 357 项/16 拒收（10 格柱逐格重放、CFL=1 base 探针 `k=0.0124030558655`、零速纯扩散/`sigmaK`/`sigmaEps`/CFL=2/`transport false` 孪生、均匀初值、2 步续算与重启、16 拒收），EE 4/4 绿，在册 523→524。边界：一阶迎风+显式扩散、`ddt Euler`、无壁面函数/粗糙度、不改动量。P1-11 仍余可压 VOF、VOF-DPM 耦合、k/ε 壁面函数、DPM 多组分/破碎聚并/DEM。
**进展（§5.580，EEWALLFUNC）**：P1-11 EE 壁面函数子项已交付代数平衡 k-ε 壁面律：`turbulence{ wallFunction true|false; [kappa 0.41; E 9.0; yPlusLam 11.225;] }` 对 `bounds.walls` 边界面的 owner 格取最近壁面距离 `y` 与内法向，以混合物切向速度 `U_t` 解 `uLogMin=(yPlusLam ν/y)/κ·ln(E yPlusLam)`；`U_t≤uLogMin` 走线性底层 `u_τ=√(U_t ν/y)`，否则二分对数律 `U_t=(u_τ/κ)ln(E y u_τ/ν)`；壁格赋 `k_w=u_τ²/√Cμ`、`ε_w=u_τ³/(κy)`、`P_w=ε_w`，`U_t=0` 取 1e-30 下限，并在源汇步处覆盖局部源更新，非壁格保持原更新；checkpoint 增 `turbulenceWallFunction` 元数据。`verify.eulerEulerWallFunction` 150 项/7 拒收（1×1×1 base `u_τ=0.391974039`、`k=0.512145491722`、`ε=14.6888588136`；kappa 0.5/E 10/yPlusLam 5000 分支切换/低速黏性底层/零速下限/`wallFunction false` 与删键一致/1×2×1 非壁格隔离/2 步重启/元数据拒收），EE 5/5 绿，在册 524→525。边界：仅代数壁面 Dirichlet 状态，不做壁面动量剪切/粗糙度/传热壁面函数、不改动量。P1-11 仍余可压 VOF、VOF-DPM 耦合、k/ε 动量剪切壁面函数、DPM 多组分/破碎聚并/DEM。

**进展（§5.594，DEMCONTACT）**：P1-11 的 DEM 子项已交付两球 DEM 法向接触独立点元 `chflow-3d-dem`：`dem{ radius; density; stiffness; restitution; v0; dt; [steps; gap;] }`，等效质量 `m*=m/2` 的 Kelvin–Voigt `F=kδ+γ(−s')` + 阻尼按 `ζ=−ln e/√(π²+ln²e)` 标定、速度 Verlet；`verify.demContact` 63 项/13 拒收（基例 `R=0.01,ρ=2500,k=1e4,e=0.6`：`maxOverlap=0.0011509459452, contactTime=0.002302, restitution=0.600246482615, momentumFinal=0, energyRatio=0.360295839892`；弹性 e=1 能量 1、e=0.2 更低、刚度×4 重叠减半、密度×8 重叠×√8、dt 收敛）。边界：仅两球法向接触验证 app，无切向摩擦/多球/Hertz，未接入 dpm 跟踪；P1-11 仍余可压 VOF、VOF-DPM 耦合、DPM 破碎聚并等。

**进展（§5.595，DPMPOP）**：P1-11 的 DPM 聚并子项已交付 0D 离散 Smoluchowski 常核总体平衡点元 `chflow-3d-dpm-pop`：`population{ numberDensity; kernel; dt; steps; [classes=32;] }`，质量类 k+1、RK4；`verify.dpmPopulation` 64 项/15 拒收（基例 τ=2：`numberFinal=333.333333332, massFinal=999.99999988, meanMass=2.99999999966, maxRelError=3.58e-13`；独立解析 `n_k=N0τ^k/(1+τ)^{k+2}`、τ=1/2、缩放、dt 收敛、截断尾部）。边界：仅 0D 常核聚并验证 app，无破碎/空间输运/O'Rourke 效率，未接入 dpm 跟踪。

**进展（§5.596，DPMTAB）**：P1-11 的 DPM 破碎子项已交付 TAB 液滴变形/破碎点元 `chflow-3d-dpm-tab`：`tab{ radius; rhoL; rhoG; muL; sigma; vRel; dt; steps; [yCrit=0.5;] }`，`y''+Ay'+By=C`（A=5μ/(ρR²), B=8σ/(ρR³), C=2ρ_gU²/(3ρR²)）RK4 至 `y≥yCrit`；`verify.dpmTab` 67 项/12 拒收（基例 A=5,B=576000,C=320000,We=13.3333,ySteady=0.555556, breakupTime=0.001942 对解析 0.00194144；U=5 不破碎、粘度/σ/R/ρ_g 缩放、dt 收敛）。边界：仅 0D 常速度 TAB 验证 app，无子滴分布/耦合，未接入 dpm 跟踪。

**进展（§5.581，EEROUGH）**：P1-11 EE k-ε 壁面函数增粗糙度：`turbulence{ wallFunction true; [roughnessHeight ks; roughnessConstant Cs;] }`（缺省 `0` / `0.5`），对数律改为 `U_t=(u_τ/κ)ln(E y u_τ/ν/(1+Cs ks u_τ/ν))`，分支阈值 `uLogMin=(uLam/κ)ln(E yPlusLam/(1+Cs ks uLam/ν))`；`ks=0`/删键逐位回到 5.580，低速黏性底层不受粗糙度影响；日志仅 `ks>0` 输出 `wallRoughness height ... constant ...`，checkpoint 增 `turbulenceWallRoughness` 元数据。`verify.eulerEulerWallRoughness` 123 项/4 拒收（基例 `ks=0.5 mm, Cs=0.5`：`u_τ=0.697241`、`ks⁺=344.762`、`k=1.6204833865017461`、`ε=82.673228881793776`；`ks=0.1/0.5/1 mm` 单调、`Cs=0.25`、显式 `ks=0` 与删键/5.580 光滑基例逐位一致、低速底层、零速下限、2 步与 checkpoint 重启、元数据不匹配/负值/无 wallFunction/未知键拒收），EE 6/6 绿，在册 525→526。边界：仅粗糙度对数律，不做动量剪切/传热壁面函数。P1-11 仍余可压 VOF、VOF-DPM 耦合、DPM 多组分/破碎聚并/DEM。

**进展（§5.582，EEWALLSHEAR）**：P1-11 EE 壁面动量剪切子项已交付：`turbulence{ wallFunction true; wallShear true; }`，在每个声明的壁面 owner 格复用 5.581 粗糙度壁面律的 `u_τ` 与最近壁面 `y,n,A_w`，构造 `F_wall=-ρ_m u_τ²(A_w/V)t_hat`，按相质量份额 `w_k=α_k ρ_k/ρ_m` 加入两相动量 RHS（总力严格等于 `F_wall`，等速两相获得同一加速度）；`false`/删键逐位回到 5.581，`wallShear true` 需 `wallFunction true`，checkpoint 增 `turbulenceWallShear` 元数据。`verify.eulerEulerWallShear` 120 项/3 拒收（粗糙基例 `UG=UL=9.99756927492`、`k=1.6204833865`、`ε=82.6732288818`；光滑 `9.99923178176`、低速黏性 `0.00999999494404`、零速、`alphaG0=0.8` 等速、斜切向 `(10,0,3)`、`UG=10/UL=8` 曳力对与动量闭式、`wallShear false` 与删键逐位一致、2 步/checkpoint 重启、元数据/布尔/缺 wallFunction/未知键拒收），EE 7/7 绿，在册 526→527。边界：显式步初壁面剪切进动量 RHS，不做壁面法向力或分相壁面摩阻。P1-11 仍余可压 VOF、VOF-DPM 耦合、DPM 多组分/破碎聚并/DEM。

**进展（§5.585，DPMSPECIES）**：P1-11 DPM 多组分传质子项已交付：`dpm{ heatTransfer{ model evaporation; Tsat ...; components{ <name>{ massFraction; latentHeat; volatility; } } } }`，常数相对挥发度 `Y_i=m_i/m`、`Z_i=Y_iα_i/ΣY_jα_j`、`L_mix=ΣZ_iL_i`、`mDot=Qdot/L_mix`、`dm_i=dm·Z_i`；某组分余量不足时按当前量截断并把余量按剩余 `m_iα_i` 权再分配，`m=Σm_i`、`d=(6m/(πρ_p))^(1/3)`，耗尽时计入全部余量并置 `evaporated`；`components` 仅允许 `evaporation`、至少 2 个、允许键 `massFraction/latentHeat/volatility`、分数和 1±1e-12、正值，无 `components` 路径与日志逐位不变，`dpm heat species summary: n <N> <name> <mass> ...` 按声明顺序累计。`verify.dpmSpecies` 118 项/6 拒收（基例 `maxSteps=10`：末帧 `mass=2.91741454504e-07, d=0.000653115276257, compA=2.75093505867e-07, compB=4.80362590826e-07`；全耗尽孪生两组分各回到初值 `5.23598775598e-07`、等挥发度孪生 `compA=compB=3.49816893374e-07`、单组分孪生无 species 行并回到 `mDot=hAΔT/L`；拒收 6 条），DPM 热相关 2/2 绿，在册 529→530。边界：常数相对挥发度+热限蒸发，不向载气反馈组分源/组成场，不含泡露点/活度；DPM 破碎/聚并/DEM、可压 VOF、VOF-DPM 耦合仍余，P1-11 其余未动。

**进展（§5.598，VOFDPM）**：VOF↔DPM 耦合子项已交付单 VOF 气相单元与单 DPM 液滴 0D 双向 Schiller–Naumann 曳力点元 `chflow-3d-vof-dpm`：`mg=alphaG*rhoG*V`, `mp=4/3*pi*rhoP*r^3`，RK4 同步推进两相速度；`verify.vofDpmCoupling` 67 项/17 拒收（基例 `ugFinal=0.996200300127, upFinal=0.979680447691, slipFinal=0.016519852436, momentumResidual=1.02e-20`；独立 Python RK4、dt 减半、r×2、alphaG=1、零滑移、反向镜像、Re>1000 分支），在册 542→543。边界：0D 单单元-单液滴动量交换，不含蒸发传热/升力/虚拟质量/网格映射，未接入 3D `vof`/`dpm`；P1-11 其余未动。
**进展（§5.650，VOFIELD）**：P1-11 场级 VOF 子项已交付：`PisoSolver` 增 `compressibility` Wood 存储项 `C=β_K V/dt` 进压力方程（与 `densityEos`/ALE 互斥），`vofApp` 解析 `compressible{...}` 与 `vofDpm{...}` 并逐单元施 Schiller–Naumann 双向曳力/颗粒速度更新与动量源；40×40 液滴基例 `pIn=0.510507`，可压 `0.398628`/`cont=8.37e-15`/质量守恒 0，VOF-DPM `0.514335` 且滑移/曳力非零；`verify.vofFieldCoupling` 16 项 + 5 拒收，在册 593→594。边界：Wood 为单方程压力存储项，VOF-DPM 为单元曳力源（不含蒸发/升力/虚拟质量/解析界面映射），DPM 破碎聚并/DEM 仍点元。
**进展（§5.654，DPMPOPFIELD）**：P1-11 DPM 场级收口子项已交付：`dpm{ population{ breakupWe; surfaceTension; coalescenceKernel; demStiffness; demRestitution; } }` 在轨迹后对活动/终止粒子做 TAB-Weber 破碎（We 判据、两子粒等质量）、同单元重叠粒子聚并（`coalesced`）、Kelvin–Voigt 法向接触冲量/DEM 接触统计，并以云团体积矩 `M0..M3` 调 `quadratureFromMoments` 得 2 节点/权重，与 QMOM 矩法统一；`dpmApp` 输出 `dpm population` 与 `dpm pbm moments`。`verify.dpmFieldPopulation` 14 项/0 失败/2 拒收（破碎 `breakup=2, quad=1, M0=200`；聚并 `coalescence=1`；DEM `demContacts=1, demMaxOverlap=6.002e-4`）。边界：后处理闭合，非持续子粒轨迹/多步软球 DEM；PBM 为云团矩报告非空间 PBM 输运。

### P1-12 Fluent 燃烧与化学
**目标**：详细机理输运、flamelet/EDC/PDF 输运、预混火焰速度、点火、NOx/soot、湍流-化学相互作用。
**落点**：`src/3d/apps/combustionApp.cpp`、`combustionDetailedApp.cpp`、`src/3d/src/fields/`、`solvers/`。
**步骤**：先详细机理组分输运（扩散+源项+温度耦合）；再做 EDC/flamelet 闭合；补点火/预混火焰速度/NOx/soot 各自 opt-in；验收：0D/1D 层流火焰速度/点火延迟/激波点燃等解析/文献锚、元素守恒、默认孪生。

**进展（§5.589，COMBTEMP）**：温度耦合子项已交付稳态单步燃烧的温度反馈：`combustion{ thermal{ rho; cp; conductivity; heatRelease; } }` 将能量方程 `div(phi T)−div(α∇T)=(Q/cp)k(T)Yf Yo`（`α=κ/(ρcp)`）与逐格 `k(T)` 的物种求解做阻尼 0.5 Picard 联立，`temperatureValue` 给 Dirichlet 且至少一个 patch 必填，`combustion cell` 行尾追加 `T/source`、VTK 追加 `T/thermalSource`；日志 `combustion thermal: ... Tmin/Tmax/Tmean/source/iters/converged`。`verify.combustionThermal` 1049 项/10 拒收（40 格基例 `Tmax=1221.49556226 K, source=0.0167189879414`；逐格 `k(T)/rate/source` 与 5 点稳态物种+能量残差重算，`Q=0` 孪生 T=1200 且物种回到 legacy，Q×2 升温、κ×2 降温），燃烧 3/3 绿，在册 533→534。边界：仅单步全局反应、稳态局部 Picard（无瞬态、无详细机理/EDC/flamelet、无点火/火焰速度/NOx/soot），`rho/cp/κ/Q` 常数、无组分热容/焓流输运；P1-12 其余未动。

**进展（§5.597，IGNITION）**：点火子项已交付 0D 均匀定容单步 Arrhenius 点火延迟点元 `chflow-3d-ignition`：RK4 积分 `dYf/dt=−w, dYo/dt=−s w, dT/dt=(Q/cp)w`，取离散最大放热率时刻为点火时刻，输出 `ignitionTime/maxHeatRelease/Tign/Tfinal/YfFinal/YoFinal/energyResidual/stoichResidual`；`verify.ignitionDelay` 67 项/19 拒收（基例 `ignitionTime=0.0003523, Tfinal=2666.6433432, energyResidual=2.10e-9`；独立 Python RK4、dt 减半、T0=1100 K、A 减半、stoich=2、缺省 stoich 孪生），在册 541→542。边界：仅 0D 单步化学点元，无详细机理/EDC/flamelet/预混火焰/NOx/soot，未接入 3D `combustion{}`；P1-12 其余未动。

**进展（§5.599，NOX）**：NOx 子项已交付准稳态扩展 Zeldovich 热力 NO 点元 `chflow-3d-nox`：三步 Arrhenius 速率、`Nss=r1/(k2O2+k3OH)`、`dNO/dt=2r1` 与 N 瞬态闭式；`verify.nox` 70 项/18 拒收（基例 `k1=838.171461742, lambda=143173059.449, nSteady=4.09797782821e-09, NOFinal=0.000117339906666`；短时瞬态、T=2100/1800、O/N2/NO0、O2/OH 分支、O=0 与退化池拒收），在册 543→544。边界：仅常 T/常自由基池 0D 点元，无 O/OH 平衡/N2O/3D 输运耦合；P1-12 其余未动。

**进展（§5.606，EDC）**：EDC 子项已交付 Magnussen 细结构尺度+0D 部分搅拌反应器点元 `chflow-3d-edc`：`edc{ rho; mu; k; epsilon; preExponential; activationTemperature; heatRelease; cp; YfIn; YoIn; Tin; Yf0; Yo0; T0; [stoich;] dt; steps; }`，`tauStar=Ctau√(ν/ε), gammaStar=Cxi(νε/k²)^0.25`，RK4 积分单步化学+储库混合；`verify.edc` 109 项/30 拒收（基例 `tauStar=0.00182552589683, gammaStar=0.202171183757, T=1010.44975074`；独立 Python RK4、k/ε/ρ/μ 尺度律、混合解析松弛、s=2 守恒不变量、dt 收敛、A/Tin 单调与 30 拒收）。边界：0D 单步 PSR/EDC 尺度，不含 3D 湍流-化学输运、详细机理或 flamelet/PDF；P1-12 其余未动。
**进展（§5.622，FLAMESPD）**：P1-12 预混火焰速度子项已交付 `chflow-3d-flame-speed`（Metghalchi–Keck `SL0/α/β/T^α/p^β` 相关式）；`verify.flameSpeed` 30 项/17 拒收（基例 `SL0=33.33264, alpha=2.18, beta=−0.16, SL=116.756186535`；φM 峰值、显式指数、温压缩放、17 拒收）。边界：经验相关式点元，不含详细机理/Markstein/3D 火焰面；P1-12 其余未动。
**进展（§5.628，BETAPDF）**：P1-12 flamelet/PDF 首增量已交付 `chflow-3d-beta-pdf`（假定 β-PDF 参数 a/b/logBeta/矩/均值处密度）；`verify.betaPdf` 26 项/11 拒收（基例 `a=b=2.625, logBeta=−2.80870854634, pdfAtMean=1.74364928902`；对称/不对称/方差单调、11 拒收）。边界：单标量 PDF 点元，不含正交求积/火焰面方程或 3D 燃烧接线。
**进展（§5.653，COMBFIELD）**：P1-12 3D 场级燃烧链路已交付：`combustion{ model steady|edc|flamelet|detailed; ... }`，EDC 以细结构分数 `γ_fine=γ*/(1+γ*)` 缩放速率，flamelet 解 `Z` 方程并以 Beta-PDF 在 `zSt` 处加权速率，detailed 用 `detailedChemistry{ A1/E1/A2/E2 }` 对 3D `Yf/Yr` 做稳态对流-扩散-反应 Picard；`combustionApp` 输出 `Yr`/`Z` VTK 与 detailed 单元行，EDC/flamelet 校验冲突配置并拒收。`verify.combustionField` 16 项/0 失败/4 拒收（EDC `gammaFine=0.751439`；flamelet `Z=0.0125..0.9875, pdfMax=2.6946`；detailed `YrMax=0.042516, fuelIters=48`）。边界：detailed 固定温度且不与 `thermal{}` 同用，EDC 为代数分数缩放，flamelet 为假定 PDF 而非对冲火焰面库；不含多步机理/3D 点火/NOx/soot。
**进展（§5.632，FLAMELETCHI）**：P1-12 flamelet 标量耗散子项已交付 `chflow-3d-flamelet-chi`（tanh 混合层解析 Z/∇Z/χ 与 β-PDF 权重）；`verify.flameletChi` 45 项/14 拒收（基例 `chiMax=0.00625, chiSt=0.00441, etaSt=−0.423648930194, pdfAtSt=2.6748722436`；zSt=0.5 峰值、对称/单调、D/δ 标度、14 拒收）。边界：常密度混合层点元，不含火焰面方程/详细机理/3D 接线。

### P1-13 Fluent 传热与 CHT 残余
**目标**：沸腾/冷凝、固-流接触热阻/壳导热、多区辐射换热、完整相变应力。
**落点**：`src/3d/apps/{chtApp,meltingApp,p1App,radiationDoS2sApp}.cpp`、`src/3d/src/solvers/`、`fields/`。
**步骤**：逐项 opt-in；以解析传导/接触热阻/沸腾曲线为锚；验证能量守恒与默认孪生。

**进展**：§5.569 CHTCONTACT 已交付接触热阻：`cht{ contactResistance Rc; }`（m²·K/W，有限 ≥0）在固-流界面插入 `q=(T_s−T_f)/Rc` 跳跃，串联热阻 `L_s/k_s+L_f/k_f+Rc`，1D 闭式 `Ts=466.666666667 K / Tf=433.333333333 K / q=133.333333333 W/m²`（Rc=0.25，Rc=0.5 单调臂），层内线性剖面逐格闭合、`Rc=0`/删键逐字节不变，app 新增 `cht contact` 行（仅 Rc>0），`verify.chtContact` 129 项/3 拒收，在册 514→515；**进展（§5.586，CHTSHELL）**：P1-13 壳导热子项已交付 `cht{ shellConduction{ layerN{ thickness; k; } } }`：按声明顺序从固体界面到流体侧串联 `R_shell=Σ t_i/k_i`（接触热阻排在其后），`R_tot=L_s/k_s+R_shell+Rc+L_f/k_f`、`T_f=T_s−q(R_shell+Rc)`、层外表面节点 `T_node,i=T_s−qΣ_{j≤i}t_j/k_j`；至少一层、仅 `thickness/k` 有限正、未知/缺键响亮拒收，无壳层 stdout 与 5.569 一致，仅壳层输出 `cht shell`/`cht shell node` 行。`verify.chtShell` 340 项/7 拒收（基例 `R_shell=0.015, q=132.013201321 W/m², Ts=466.99669967 K, Tf=432.01320132 K, nodes 466.336633663/465.01650165 K`；单层 `q=132.450331126`、反序仅改节点序、无壳回到 `q=133.333333333/Ts=466.666666667/Tf=433.333333333`、仅壳 `q=158.102766798`；拒收 7 条），CHT 3/3 绿，在册 530→531。边界：稳态串联薄壁热阻+层节点温度，不含壳热容/面内导热/三维壳网格；**进展（§5.587，RADZONE）**：P1-13 多区辐射换热子项已交付 S2S 透明极限多区灰面串列：`radiation{ zones{ zoneN{ temperature; emissivity; } } }` 按声明顺序对相邻区建视角因子 1 的两表面围场，`q_i=σ(T_i⁴−T_{i+1}⁴)/(1/ε_i+1/ε_{i+1}−1)`、`J_a=E_a−q_i(1−ε_a)/ε_a`、`G=2·mean_i(J_a+J_b)`、区净吸收 `−q_0 / q_{i−1}−q_i / q_{M−2}`（总和 0），输出 `RADDO zones/gap/zone` 行，summary `qLeft=q_0, qRight=−q_{M−2}, volSrc=Σ内部Q`，无 zones 与旧 S2S 逐字节一致；至少 2 区、仅 s2s、逐区仅 `temperature/emissivity` 且值域校验、7 条响亮拒收。`verify.radiationZones` 318 项/7 拒收（基例 1500/1000/600 K 与 ε=1/0.8/0.6：`q_0=184287.168617, q_1=25750.4029268, zoneNet=-184287.168617/+158536.765691/+25750.4029268, G=464620.125296, balance=0`；双区黑孪生对旧无 zones 路径一致、双区灰 `q/1.5`、等温全零且 `G=4σT⁴`），辐射 4/4 绿，在册 531→532。边界：透明无限平行等面积面、仅相邻视角因子 1，不含非相邻角系数矩阵或参与介质多区 DO；**进展（§5.588，MELTSTRESS）**：P1-13 相变应力子项已交付 `meltingApp` 顶层 opt-in `phaseStress{ youngModulus; poissonRatio; thermalExpansion; referenceT; [residualStrength]; }`：`strength=1−(1−r)f_l`、`sxx=szz=−Eα(T−T_ref)/(1−ν)·strength`、`syy=0`、`svm=|sxx|`，每 report 帧打印 `phaseStress: maxVm/meanVm/maxSxx/minSxx` 与 `reportCells` 时逐格 `stressCell`，VTK 追加应力场；未知/缺键、E≤0、ν∉(−1,0.5)、α<0、r∉[0,1] 共 8 条拒收，无块时 stdout 与原路径一致。`verify.meltingStress` 2228 项/8 拒收（基例 `E=2e11,ν=0.3,α=1.2e-5,T_ref=275,r=0.05` 末帧 `maxVm=48301659.2921, meanVm=12252197.1131, maxSxx=48301659.2921, minSxx=-3837383.34663`；逐格由 T/fl 重算；无应力孪生 t/cell 逐行一致，r=0 液相零应力，referenceT=300 改变幅值），熔化 3/3 绿，在册 532→533。边界：约束平面应力诊断，不做力学平衡/结构耦合、三维应力张量或塑性/蠕变；P1-13 余项（沸腾/冷凝 3D）未动。

**进展（§5.607，BOILING）**：P1-13 沸腾/凝结子项已交付四关联式点元 `chflow-3d-boiling`：`boiling{ rhoL; rhoV; muL; muV; kL; kV; cpL; cpV; hfg; sigma; deltaT; gravity; [Csf;] [s;] [L;] }`，输出 Rohsenow `qNuc/hNuc`、Zuber `qCHF`、Bromley `qFilm/hFilm` 与 Nusselt `qCond/hCond`；`verify.boiling` 104 项/31 拒收（基例 `qNuc=143870.18158, qCHF=1259934.65708, qFilm=1250.88262186, qCond=65115.0658154`；缺省孪生、ΔT/Csf/s/Pr/L 尺度律、状态重算）。边界：经验关联式点元，不含 3D 壁面成核/气泡动力学、过冷/流向效应或与 VOF/CHT 双向耦合；P1-13 余项仍未动。
**进展（§5.637，RADSURF）**：P1-13 多区辐射换热子项已交付 `chflow-3d-rad-surface`（灰体漫射表面辐射度线性网络，角系数行和/面积互易校验与 `J/q/sumQ/residual`）；`verify.radSurface` 55 项/18 拒收（平行板基例 `q=±27735.5270495 W, sumQ=0, maxResidual=3.64e-12`；黑体/等温/低ε/温度缩放/三表面/自见角系数、18 拒收）。边界：给定角系数表面网络点元，不含气体参与介质 P1/DO 求解或 3D 接线；P1-13 其余未动。

### P1-14 Fluent 网格、BC 与离散残余
**目标**：CAD 导入/几何修复、边界层 prism 自动生成、原生多面体网格、非共形/映射界面、网格质量修复；非共形映射界面/跨 patch 映射、时间相关剖面、SIMPLE 稳态带回流控制 pressureOutlet。
**落点**：`src/3d/src/mesh/`、`src/3d/src/io/`、`src/3d/src/solvers/`、`src/3d/apps/{simpleFoamApp,pisoFoamApp,openFoamMeshApp}.cpp`。
**步骤**：先低风险 BC/离散项（时间相关剖面、稳态 pressureOutlet 回流控制、跨 patch 映射）；再网格修复/棱柱层/CAD；每项独立锚（几何守恒、通量闭合、默认孪生）。

**进展**：§5.560 PROFTIME 已交付时间相关剖面入口（`profile{ time{ t; factor; } }`，`U_face(t)=spatial×factor` 由 `chflow-piso-foam` 每步新时刻重写、SIMPLE 拒收；`verify.profileTime` 49 项/14 拒收，本机在册 505→506）；§5.561 SIMPLEOUT 已交付稳态 `type pressureOutlet` + `backflow` 回流控制（SIMPLE 预测通量阶段回灌、压力泊松按真实回流量闭合，正向与普通 outlet 孪生逐字节相同，反向 8/8 面闭合 3.3e-9/流量 −0.003，三臂回流单调改压力水平，14 拒收 + PISO 补拒 `UType profile`；`verify.simplePressureOutlet` 43 项/14 拒收，本机在册 506→507）；**进展（§5.590，PATCHMAP）**：跨 patch 映射子项已交付平面非共形 patch 精确面积重叠映射 `PatchMapping` + `chflow-3d-patch-map`：供体/接收平行四边形网格 `x=origin+(i/nu)u+(j/nv)v` 在接收平面投影后逐对做凸多边形裁剪得 `A_ij`，双向权重 `A_ij/a` 给出一致平均与全覆积分守恒，旋转/平移/非共形加密与部分覆盖显式报告 `donorUncovered`；11 条响亮拒收（非平行、零/共线边、nu/nv 非正、缺 origin、values 数不符、未知键、双端无值等）。`verify.patchMap` 717 项（3×2→4×3 基例 `donorIntegral=receiverIntegral=3.5, donorBalance=0`；均匀/线性/30°旋转部分覆盖/互换/单端 twins；独立 Python 裁剪逐面重算），在册 534→535。边界：仅平行平面平行四边形 patch 对的点元/独立 app，尚未接入求解器边界通量或非平面/三角曲面；**进展（§5.591，STLREPAIR）**：CAD 几何修复子项已交付 `StlGeometry` + `chflow-3d-stl-repair`：ASCII STL 面片汤按容差空间哈希焊接、剔除退化/重复面、连接分量跨共享边统一绕向并对闭合分量负体积翻正，报告开放边/非流形边/分量/面积/体积并可输出修复后 STL；`verify.stlRepair` 416 项/13 拒收（单位立方体 14 入→12 出 `area=6, volume=1, closed=1`，全内翻翻正、缺面开放边 4、双体 2 分量、共边四面体非流形边 1、幂等与独立 Python 重算）。边界：仅三角面片修复，不含 B-rep/CAD 三角化、网格质量修复与边界层棱柱；P1-14 余项（网格质量修复/棱柱层/三角化）未动。
**进展（§5.621，PRISM）**：P1-14 棱柱层子项已交付 `chflow-3d-prism-layer`（几何增长层厚总厚/末层/均值）；`verify.prismLayer` 20 项/11 拒收（基例 `totalThickness=7.4416e-05, lastHeight=2.0736e-05`；r=1/n=1/闭式/单调、11 拒收）。边界：层厚几何点元，不含棱柱网格生成/质量检查/求解器导出；网格质量修复/三角化未动。
**进展（§5.624，MESHQUAL）**：P1-14 网格质量修复子项已交付 `chflow-3d-mesh-quality`（2D 三角形最小角/半径比度量 + 严格改善最小角的内部边翻转修复）；`verify.meshQuality` 22 项/10 拒收（基例正方形 `minAngleDeg=45, maxRadiusRatio=2.41421356237`；翻转臂 `2.9357→17.1857°`、翻边 1 次、面积守恒、10 拒收）。边界：2D 三角网格点元，不含 3D 多面体质量/节点光顺/求解器导出。

**进展（§5.600，MESHDEFORM）**：P1-16 自动网格变形子项已交付 2D 结构化四边形加权 Jacobi Laplace 光顺点元 `chflow-3d-mesh-deform`：`meshDeform{ nx; ny; mode translate|shear|bump; lx; ly; amplitude; iterations; omega; }`，输出位移统计、四边形 `minScaledJacobian/minCellArea` 与分段线性边界精确面积闭合；`verify.meshDeform` 70 项/19 拒收（bump 基例 `centerY=0.0284676374955, minScaledJacobian=0.956193452635, areaError=0`；shear 解析场、translate 刚体、零/负幅值、欠松弛部分收敛、独立 Python Jacobi），在册 544→545。边界：独立 2D 点元，不含弹性/RBF/弹簧运动、局部重划、棱柱层或 3D 求解器读取；P1-14 余项（网格质量修复/棱柱层/三角化）与 P1-16 其余未动。

**进展（§5.605，MASS6）**：P1-16 完整 6×6 附加质量子项已交付椭球势流积分+Lamb 系数点元 `chflow-3d-added-mass6`：`addedMass6{ rho; axes (a b c); [offset (rx ry rz);] [rotation (axis_x axis_y axis_z angle);] }`，输出 36 项对称矩阵 `[[M,−MS],[SM,SᵀMS]]`、Lamb `k`、Jacobian 特征值；`verify.addedMass6` 256 项/18 拒收（基例 `k=0.201058488198 0.479289795977 1.03499779467, symmetryError=0, minEigenvalue=0`；球体 `k=0.500000000067`、旋转椭球闭式、90° 旋转交换、纯偏移解析、联合旋转动能不变、ρ/axes 缩放）。边界：椭球平动附加质量+参考点偏移平行轴耦合，不含自身转动附加惯量、记忆项或 3D 应力双向耦合；P1-16 其余未动。
**进展（§5.623，AMRBALANCE）**：P1-16 AMR 子项首增量已交付 `chflow-3d-amr-balance`（一维 dyadic 叶层级 2:1 平衡迭代、体积/层级计数）；`verify.amrBalance` 19 项/9 拒收（基例 `levels (2 3 3 1)` → `before=1, after=0, iterations=1, cells=5, volume=1`；多层级联/单根/均匀/9 拒收）。边界：一维层级平衡点元，不含 3D octree 邻接搜索/数据回填/网格生成。
**进展（§5.631，NONCONF）**：P1-16 多块/并行非一致界面首增量已交付 `chflow-3d-nonconforming`（2:1 粗/细面双向守恒投影与不一致度）；`verify.nonConforming` 37 项/12 拒收（基例 `c2f=(1 1 2 2 3 3), f2c=(1 2 3)`、`residual=0/mismatch=0`；线性精确、常数保持、缩放/反号、非匹配臂、12 拒收）。边界：1D 等宽界面点元，不含 3D 多块拓扑/并行通信或求解器接线。

**进展（§5.639，POLYVOL）**：P1-14 原生多面体网格首增量已交付 `chflow-3d-poly-mesh`（闭合三角多面体体积/形心/表面积，闭合流形与一致绕向校验）；`verify.polyMesh` 46 项/17 拒收（单位立方体 `volume=1, area=6, centroid=(0.5 0.5 0.5)`；四面体/平移/缩放/长方体/细分/17 拒收）。边界：仅三角化闭合表面几何点元，不含 CAD/多面体 FVM/网格生成；P1-14 其余未动。
**进展（§5.656–§5.657，MESHFRONT）**：P1-14 前处理进入求解器子项已交付：`writePrismLayerGmsh` 为矩形底面生成 Gmsh 2.2 六节点棱柱边界层（几何增长、超厚线性缩放），`prismLayerApp` 支持 `output/base/nx/ny`，生成网格经 `chflow-simple-foam` 以 `prism 48` 读入运行；`solveNonConformingDiffusion` 在 1:2 粗/细块上用 `fvMatrix::laplacian` 与共享界面 trace 做通量平衡迭代，`nonConformingApp` 输出迭代/跳变/残差与两侧场。`verify.meshFrontEnd` 11 项/0 失败/2 拒收（60 节点/48 棱柱/厚 0.0364；非共形 132 次收敛、`jump=0, residual=8.478e-11`，粗 4 单元/细 16 单元单调）。边界：矩形底面棱柱、平面 1:2 扩散验证；不含任意三维非结构非共形切割/Schur 整体耦合/并行。
### P1-15 Fluent 线性代数与并行
**目标**：稀疏直接解、几何多重网格、GPU 设备核、并行 AMG、动态负载均衡、MPI 覆盖面（VOF/Euler-Euler/可压/湍流/能量）。
**落点**：`src/common/`、`src/3d/src/discrete/`、`src/3d/src/parallel/`、`src/3d/apps/mpi*.cpp`。
**步骤**：① 稀疏直接解/几何多重网格接入压力方程（默认路径不变）；② MPI 覆盖逐模型（先可压，再多相）与并行 AMG；③ GPU 内核（Kokkos/CUDA 条件编译，无硬件时如实登记未验证）；④ 并行一致性锚（np=1/2/4 逐格差/通量守恒）。
**风险**：GPU 验证依赖硬件；不允许把未实测的加速比写进结论。

**进展（§5.592，SPARSEDIRECT）**：原生稀疏直接解子项已交付 `SparseDirectSolver`（`cf_common`，CSR→行映射稀疏 LU + 部分选主元、奇异检测、可复用因子、L/U/填充比诊断）与验证 app `chflow-3d-sparse-direct`（5 点 Poisson 制造解 `sin(πx)sin(πy)`、3×3 强制换行测试、`singularRow` 奇异拒收）；`verify.sparseDirect` 60 项/8 拒收（8×8 `nnzA=208, nnzLU=503, residual=8.33e-16, maxError=0.016115886347`；4/8/16/32 二阶收敛；10×6 与独立稠密解一致）。边界：独立内核与验证 app，尚未接入 `fvMatrix` 压力方程/通用求解路径；几何多重网格、并行 AMG、GPU 内核与 MPI 覆盖仍待。

**进展（§5.593，GEOMG）**：几何多重网格子项已交付 `GeometricMultigrid`（`cf_common`，2D 5 点 Poisson 内部节点网格 V-cycle：2+2 次 ω=2/3 阻尼 Jacobi、满权重限制×4 Galerkin 粗残差、双线性延拓、coarsest 稠密直接解）与验证 app `chflow-3d-geometric-multigrid`；`verify.geometricMultigrid` 67 项/10 拒收（m=31 基例 9 轮 `finalResidual=3.08e-9, lastReduction=0.2046, maxError=0.000803575467419`；m=7/15/31/63 均 ≤12 轮收敛、误差比值约 4.02；m=7/15 与独立稠密解一致；tolerance 1e-11 收紧轮数增加）。边界：验证 app 的 2D 内部节点 Poisson，尚未接入 `fvMatrix` 通用网格/压力方程；并行 AMG、GPU 与 MPI 覆盖仍待。
**进展（§5.626，LOADBAL）**：P1-15 动态负载均衡子项已交付 `chflow-3d-load-balance`（一维加权序列递归坐标二分 RCB 划分/负载不均衡度）；`verify.loadBalance` 21 项/10 拒收（基例 `parts=4, totalLoad=36, avgLoad=9, maxLoad=13, imbalance=1.44444444444`；连续覆盖/守恒/单分区/8 分区/10 拒收）。边界：一维 RCB 序列点元，不含三维图划分/通讯边权/MPI 重分区通信；并行 AMG/GPU/MPI 覆盖仍待。

**进展（§5.642，HALODIFF）**：P1-15 并行一致性锚首增量已交付 `chflow-3d-halo-diffusion`（一维周期单元逻辑分区 + ghost halo 交换 + 显式扩散逐格与串行对照）；`verify.haloDiffusion` 87 项/27 拒收（基例 `ranks=2, guard=1` `maxDifference=0, sum=21, conservationError=0, haloMessages=40`；ranks=1/2/4/8、guard=2/local、零步/零扩散/常场/稳定边界、27 拒收）。边界：串行仿真 MPI halo 语义，不含真实 MPI 运行时/并行 AMG/GPU；P1-15 剩余 MPI 覆盖/并行 AMG/GPU 未动。
**进展（§5.648，GEOMGFVM）**：P1-15 几何 MG 接入子项已交付：`linearSolver gmg`/`geometricMultigrid` 进入 `fvMatrix` 压力方程 `preferCG_` 分支，2×2×2 结构化聚合 + Galerkin `PᵀAP` + 2 次对称 GS + 最粗层 ≤8 稠密消元，非结构网格回退对角 CG；SIMPLE 20×4 85 次收敛、PISO 4×8 通过，与 `diagonal` 孪生一致，默认路径不变；`verify.linearGmg` 11 项 + 1 拒收，在册 591→592。边界：仅结构化/直角坐标聚合，粗层稠密解面向小规模，未做并行/MPI 几何 MG；并行 AMG/GPU 按约束不动。
**进展（§5.647，LINEARDIRECT）**：P1-15 稀疏直接解接入子项已交付：`linearSolver direct` 进入 `fvMatrix` 白名单与 solve 分派，对压力方程调用 `SparseDirectSolver` 做 CSR LU 因子+回代并写真实残差 `SolverReport`，奇异降级 CG/BiCGStab 告警；SIMPLE 20×4 通道 85 次收敛、255 条 `iterations 1` 报告最大残差 2.085e-13，PISO 4×8 短算例 3 步 9 条报告、最差连续性 8.47e-21，均与 `diagonal` 孪生一致，未知词拒收；`verify.linearDirect` 15 项 + 1 拒收，在册 590→591。边界：与 `amg` 同口径仅透传压力方程；纯 C++ map/向量 LU 面向中小系统（80 格 0.20 s），未做大规模填充/内存/墙钟认证；几何 MG 见 §5.648 已接 `fvMatrix`（结构化路径）；并行 AMG/MPI 覆盖/GPU 按约束不动。
### P1-16 Fluent 动网格/FSI/AMR 残余
**目标**：通用结构动力学/附加质量、自动网格变形/重划、一般多面体 AMR、多块/并行非一致界面。
**落点**：`src/3d/apps/{dynamicMesh6DofApp,fsiApp,slidingMeshApp,adaptiveRefineApp,oversetApp}.cpp`、`src/3d/src/mesh/`。
**步骤**：逐项 opt-in；先并行非一致界面与多面体 AMR，再结构动力学/附加质量；锚：几何守恒/GCL、能量/动量守恒、默认孪生。

**进展（§5.583，DOFADDED）**：P1-16 结构动力学/附加质量子项已交付常量对角附加质量与附加惯量：`dynamicMesh{ [addedMass 2.0; addedInertia 0.5;] }`（有限非负，缺省 0），声明式 `advanceBody` 与 `fluidStress` 臂 `advanceBodyStress` 均以 `m_eff=m+addedMass`、`I_eff=I+addedInertia` 推进；0/删键 stdout 逐字节不变，非零时输出 `dynamicMesh: addedMass ... addedInertia ...`。`verify.dynamicMeshAddedMass` 53 项/2 拒收（基例 `m_eff=4, I_eff=1`：t=2 `x=4.26122638851`、`v=3.93469340287`、`θ=-0.0609403288686`、`ω=0.136851424964`；零孪生字节一致、增大附加惯量减速、`fluidStress` gravity-x 臂载荷 `F_x=98.1 N, M_z=-4.905 N·m` 与末帧 `x=49.05, v=49.05`、GCL ≤1.8e-16、负值拒收），动网格/6DOF 3/3 绿，在册 527→528。边界：仅常量对角附加惯性，不含全 6×6 附加质量矩阵、非对角耦合或记忆项。P1-16 其余（自动网格变形/重划、一般多面体 AMR、多块/并行非一致界面、通用结构动力学）未动。

**进展（§5.584，DOFCOUPLING）**：P1-16 附加质量非对角耦合子项已交付：`dynamicMesh{ addedCoupling c; }`（kg·m，有限，缺省 0），约化 2×2 有效质量矩阵 `[[m+addedMass,c],[c,I+addedInertia]]` 必须正定（`det>0` 否则报 `addedCoupling must keep the effective mass matrix positive definite`），声明式 `advanceBody` 与 `fluidStress` 臂 `advanceBodyStress` 均按逆矩阵闭式求解 `v',ω'` 后 RK4 推进；`c=0`/删键 stdout 逐字节回到 5.583，日志仅非零追加 `addedCoupling ...`。`verify.dynamicMeshAddedCoupling` 70 项/2 拒收（基例 `c=0.8, det=3.36` 末帧 `x=4.3210630278, v=3.69044895381, θ=-0.452181573406, ω=1.14642644619`；`±0.8` 符号、近正定 `1.9`、零孪生回到 5.583 `x=4.26122638851`、`fluidStress` gravity-x 臂 `x=50.7036294547/θ=-8.16814727371` 与零耦合 `49.05/-2.03447111162`、GCL、`c=2.0/2.5` det≤0 拒收），6DOF 4/4 绿，在册 528→529。边界：仅约化 x–θ_z 2×2 对称耦合，完整 6×6 矩阵/多通道/记忆项仍缺。P1-16 其余（自动网格变形/重划、一般多面体 AMR、多块/并行非一致界面、通用结构动力学）未动。

### P1-17 3D/耦合统一 PVT 残余与通用场级耦合
**目标**：3D 混合物 PR（多组分 kij/phFlash 路由）、Mathias-Copeman/Twu α 臂、VOF/EE 可压 PR 臂、`src/bindings` 的 `readPhases` 接入 `pvt{}`；通用场级双向耦合（速度/湍流/组分/多相）与结构/声学/工艺设备联合仿真。
**落点**：`src/3d/apps/{FluidProperties.h,RealGasEos.h,pisoFoamApp,simpleFoamApp,vofApp,eulerEulerApp}.cpp`、`src/coupling/`（`CoupledNetwork.h`、`interfaceMap`、`solverGraph`、4 个耦合 app）、`src/bindings/`。
**步骤**：① 补 mixture PR 与输运路由（与 P0-3 共用）；② `readPhases` 接 `pvt{}`；③ 把现有 1D↔3D 耦合扩展为场级双向交换（速度/湍流/组分/多相）并复用 `ConservativeSurfaceMap`/`SolverGraph` 编排；验收：跨维逐字符物性、质量/动量守恒、默认孪生、拒收。

**进展**：§5.570 PVTTRANS 已交付 ② 的 Python 绑定缺口：`coupling_transient_bind.cpp` 在 `readPhases` 后补 `cf::coupling::applyLivePvt(spec.phases, dd)`（与稳态绑定/CLI 同口径），瞬态 `detail.phases.pvt{}` 的 PR 闪蒸覆盖 `rhoL/rhoG/muL/muG` 生效（50/50 甲烷/丙烷 300 K、4 MPa，pvt 臂 `q=1.36904421404e-4` 与手填闪蒸数孪生相对差 `2.8e-9`，与未覆盖孪生差 `5.38%`），缺/非正 T,p、缺/空 `composition` 5 条畸形 deck 均以 `phases.pvt:` 拒收；`python.coupling_transient_pvt` 30 项（`tests/check_transient_bind_pvt.py` 纯 stdlib，build-python 套件绿；主构建 `CHFLOW_WITH_PYTHON=OFF` 在册 515 不变）。余项：① 3D 混合物 PR 与 Mathias-Copeman/Twu α、VOF/EE 可压 PR 臂；③ 场级双向耦合（速度/湍流/组分/多相）与联合仿真。

**进展（§5.603，PREOS）**：P1-17 可压 PR 单组分 EOS 点元已交付 `chflow-3d-pr-eos`：`prEos{ Tc; Pc; omega; T; p; [phase gas|liquid;] }`，导数分段单调区间扫描+二分求 Z（gas 最大根/liquid 最小根），输出 `a,b,dAdT,A,B,Z,v,pCheck,relPError,zResidual,Hres,Sres,lnPhi`；`verify.prEos` 135 项/18 拒收（甲烷基例 `Z=0.997827938964, relPError=1.46e-16, Hres=−17.9704232347, lnPhi=−0.00217377422723`；临界近三重根、`p=1Pa` 理想极限、150K/1MPa gas/liquid 双根、250–500K Z 单调、Pc/ω 缩放）。边界：单组分点元，不含混合物 kij、Mathias-Copeman/Twu α、闪蒸与 3D 求解器物性路由；P1-17 其余未动。

**进展（§5.608，PRMIX）**：P1-17 混合物 PR 子项已交付 `chflow-3d-pr-mix`：`prMix{ T; p; [phase;] components{ <name>{ Tc; Pc; omega; x; } } [kij (...)] }`，二次混合规则含二元 `kij`，输出混合物 `a/b/dAdT/A/B/Z/v`、`Hres/Sres` 与逐组分 `lnPhii`；`verify.prMix` 73 项/26 拒收（甲烷/乙烷基例 `a=0.329992526585, Z=0.800888736673, lnPhiMix=−0.191235547123`；`kij` 混合项解析、纯组分退化、气液双根、低压维里极限、换序不变、26 拒收）。边界：经典 α + 二次混合，不含 Twu/MC α、闪蒸 VLE 或 3D 物性路由；P1-17 其余未动。
**进展（§5.620，FLASH）**：P1-17 闪蒸 VLE 子项已交付 `chflow-3d-flash-rr`（Rachford-Rice 二分 + 逐组分 x/y）；`verify.flashRR` 21 项/10 拒收（基例 `beta=0.857142857143, sumX=1, sumY=1, residual=−1.11e-16`；全液/全气/K=1/二元解析、10 拒收）。边界：常 K 等温闪蒸点元，不含 EOS 逸度迭代/Twu α/3D 场级耦合。
**进展（§5.627，ALPHA）**：P1-17 α 臂已交付 `chflow-3d-alpha-fn`（Mathias–Copeman 与 Twu α(T) 及解析导数）；`verify.alphaFn` 26 项/13 拒收（基例 MC `α=0.867188993125`、Twu `α=0.846944819764`；临界 α=1、亚临界、ω=0、c3 缺省/变化、13 拒收）。边界：单组分 α 点元，不含 PR 逸度组装/混合物 kij/3D 路由。

**进展（§5.640，PRMIXALPHA）**：P1-17 混合物 PR α 臂已交付 `chflow-3d-pr-mix-alpha`（逐组分 classic/Mathias–Copeman/Twu `α(T)` 及导数进二次混合 `a/dAdT`，气液根选择）；`verify.prMixAlpha` 90 项/29 拒收（基例 `a=0.321039747893, Z=0.809684726187, relPError=−1.55e-16`；classic 孪生 `a=0.329992526585, Z=0.800888736673`；气液双根、标度、纯组分临界、29 拒收）。边界：混合物 PR 状态方程点元，不含逸度/剩余焓熵/闪蒸或 3D 路由；P1-17 其余未动。
**进展（§5.719，P0-2 耦合 α 回灌 + VOF/EE 漂移伙伴）**：③ 通用场级耦合的 α 双向回路首增量落地。Part A：`detail{ phases{ slipVelocity u; } }`（需 `transport yes`）把相通量变为 Wallis 漂移 `j_l = αu + u_s α(1−α)`——入口面无漂移（声明的是进口组成），漂移 Newton 线性化骑正向面（`θ = min(1, fwdFlux/|u_s·sfa|)` 阻尼保面通量对 α 单调、逆流面 θ=0），对角 `−0.9φ` 下界防贴 clamp 奇异；单调性 `|u_s| ≥ 0.9×plug` 响亮拒收；内层循环在**离散平衡残差**上接受（贴 clamp 近壁带是双重退化根，|Δα| 判据 O(1−α) 爬行、残差 O((1−α)²) 衰减 ~50 pass 收敛）。Part B：`couple{ feedback{ alpha yes; } }`（仅稳态 app）每外层 pass 把块 `alphaOutlet` 与混合密度 `α·ρL+(1−α)·ρG` 回灌 1D 行五处静水头位点（`rowGravityDensity`）；所有权劈开：行拥有持液率头、伙伴拥有其余——伙伴同时声明 gravity / 瞬态 app / 未知键 / 冻结伙伴全部拒收；台账新增 `coupled alpha-feedback` 行且行残差 `= |dpTotal − head − dpBlock|/|dpBlock|` 闭合成文。`verify.coupledAlphaFeedback` 29 s：dict 独立二分 Wallis 根逐臂锚（负滑移 +1.2%、正滑移 −2.3%、倍率 +1.2%，2.5% 带覆盖近壁足迹）、q→根依赖见证、imbalance ≤1.8e-11、`slipVelocity 0` 孪生逐位、feedback 臂 `holdup3d==alphaOutlet`（1e-12）+ `headPa=ρ_mix·g·elev`（≠ fluid.rho 头）+ 行闭合 2.05e-6 + bodyDrop 0、6 拒收。缺省逐字节不变；ctest 640→641。边界：常滑移 Wallis 一支（无流型判别/液池追迹）、feedback 仅稳态界面、持液率只进重力头（未进摩擦/惯性）。

### P1-18 Fluent 旗舰物理族尾项
**目标**：气动声学 FW-H/宽带噪声、等离子/电池等，高保真燃烧与多相反应流完整链路。
**落点**：新增 `src/3d/apps/` 对应 app 与 `src/3d/src/` 新模块。

**进展**：§5.559 FWH 已交付静止面 FW-H 声类比 app `chflow-3d-fwh`（`fwh{}` 球面时间表 + Farassat 1A，单极/偶极闭式锚 1e-4 量级、`verify.fwhAcoustics` 39 项/19 拒收；运动面、四极子体积项、宽带噪声与多相反应流串联未动）。

**进展（§5.601，QUADRUPOLE）**：四极子子项已交付远场紧致 Lighthill 点四极子 app `chflow-3d-quadrupole`：`quadrupole{ c; output{tStart;tEnd;dt;} observers{positions(...);} qxx{time(...);value(...);} ... }`，对称张量六分量时间表 4 点 Lagrange 插值 + 延迟时间二阶差分，`p = r̂_i r̂_j Q_ij/(4πc²r)`；`verify.quadrupole` 47 项/23 拒收（`Qxx=cos(2π·100t)` 基例解析最大误差 `2.33e-5`，节点面/45° 直度/1/r/`Qyy`,`Qxy` 与线性叠加），在册 545→546。边界：仅紧致远场点源，无近场项/体积分网格/运动面 Doppler/宽带噪声与 3D 耦合；P1-18 其余未动。

**进展（§5.602，BROADBAND）**：宽带噪声子项已交付声压时程基 2 FFT 单边谱点元 `chflow-3d-broadband`：`broadband{ sampleRate; pressure (...); [referencePressure 2e-5;] }`，去均值/FFT/Parseval 闭合，输出 RMS、OASPL、峰值频率/功率/级与谱质心；`verify.broadband` 58 项/11 拒收（双频基例 `rms=0.790569415042, spl=91.9382002602, peakFreq=800, centroid=1280, parsevalError=−1.11e-16`；DC/参考声压/单频/Nyquist/常数/fs 缩放/独立 naive DFT），在册 546→547。边界：仅声压时程信号处理，无 1/3 倍频程计权、流动噪声源模型或 3D 耦合；P1-18 其余未动。

**进展（§5.604，MOVINGMONO）**：P1-18 运动面单极点元已交付 `chflow-3d-moving-source`：`movingSource{ rho; c; frequency; amplitude; motion static|linear|circular; speed; [radius;] observer (x y z); t; }`，Newton 解延迟时间，计算 `M_r, Mdot_r, doppler` 与含加速度/近场项声压；`verify.movingSource` 99 项/23 拒收（基例 `te=0.0170403420554, R=4.40628370116, M_r=−0.12559105105, Mdot_r=−4.27695230032, p=−0.0283989352143, residual=4.86e-17`；静止闭式、直线逼近/远离解析、圆轨 z 轴退化、加速度项>1e-4、线性缩放/镜像/频率）。边界：单点运动单极子，无有限面积分、偶极/四极运动面或 3D 流场耦合；P1-18 其余未动。
**进展（§5.634，BATTTHERM）**：P1-18 电池集总热子项已交付 `chflow-3d-battery-thermal`（Bernardi 不可逆+可逆生热与闭式温升/稳态/τ/能量残差）；`verify.batteryThermal` 52 项/16 拒收（基例 `qTotal=2.49075, steadyState=303.181818182, tau=2020.2020202, finalTemp=302.334957103, energyResidual=−2.46e-11`；绝热/充电/冷却、标度、独立 RK4、16 拒收）。边界：单节点集总点元，不含电化学/多节点热网络或 3D 模组耦合；P1-18 其余未动。
**进展（§5.638，PLASMAION）**：P1-18 等离子首增量已交付 `chflow-3d-plasma-ion`（Debye 长度、电子/离子等离子体频率、Bohm 速度、Debye 球电子数）；`verify.plasmaIon` 45 项/12 拒收（基例 `λD=7.4339419942e-06 m, ωpe=5.64146023118e10, ωpi=2.09056645703e08, vB=1554.11497766, ND=1720.8622727`；恒等式/标度/1eV/氢臂、12 拒收）。边界：零场准中性等离子体尺度点元，不含鞘层 Poisson/电磁耦合或 Fluent plasma 接线；P1-18 其余未动。
**步骤**：以独立 app + 经典基准（FW-H 单极子/偶极子解析解等）落地；多相反应流在 P1-11/P1-12 完成后串联；验收：解析锚、守恒、默认孪生。优先级排在最后，可按业务需求裁剪。

---

## 4. 建议里程碑与检查点

| 里程碑 | 包含 | 验收检查 |
|---|---|---|
| M-A（P0 底座） | P0-1、P0-2、P0-3 | 三项 checker 入册；全量 ctest ≥ 当前 503 + 新增；默认路径逐位不变；GAP_AUDIT 三条 P0 行更新或改判 |
| M-B（OLGA/Pipesim P1 第一梯队） | P1-1、P1-2、P1-3、P1-4、P1-5 | 每包 opt-in + 独立锚；文献/来源边界登记完整 |
| M-C（OLGA/Pipesim P1 第二梯队） | P1-6、P1-7、P1-8、P1-9 | 耦合/守恒/联锁锚；全量回归 |
| M-D（Fluent P1 第一梯队） | P1-10、P1-13、P1-14、P1-15 | 基准剖面/解析锚；并行一致性；默认孪生 |
| M-E（Fluent P1 第二梯队） | P1-11、P1-12、P1-16 | 多相/燃烧/动网格分组小包交付；全量回归 |
| M-F（平台/尾项） | P1-17、P1-18 | 跨维耦合与旗舰基准；文档收口 |

**每包 PR 提交前的固定检查命令（Windows/Linux 通用）**：
```powershell
cmake --build build
ctest --test-dir build --output-on-failure -R "verify.<feature>"
ctest --test-dir build --output-on-failure
```
> 若本机构建目录不同，替换 `build` 为实际配置目录；全量回归耗时较长时先跑窄回归再跑全量。

## 5. 主要风险与回退策略
1. **公式/数据不可得**：沿用 §9.6 口径，先在计划中标记「核实失败 → 只登记边界、不落码」；不允许合成数据冒充外部真值。
2. **默认路径回归**：每包必须含「删键/缺省 vs 旧路径逐字节」孪生锚；出现差异先排查是否触发了既有门控。
3. **非线性/稳定性**：全耦合与高阶限制器采用 opt-in + 分步开关（先显式臂、再隐式臂），保留旧路径作为 fallback。
4. **规模控制**：P1-6/P1-11/P1-12/P1-15/P1-16 为 XL，必须拆成「一包一键一 checker」的小提交，禁止大爆炸式合并。
5. **性能宣称**：只报同机同文件对照实测，不允许把「迭代数下降」写成「加速比提升」（沿用 §5.418/T21 口径）。
6. **测试环境**：GUI/外部数据类验证需要真实窗口或外部硬件时，在文档注明未验证边界，不把未测写成通过。


**进展（§5.669，LOWMACH-ENERGY）**：§5.668 列下的两项能量残余已落地：`energy{ variableProperties true; }` 逐格 rho/cp/kappa 的保守焓方程（`IEnergyFluid` 新增默认空钩子 `cpField()/kappaField()/refreshPropertyFields(T)`，容量通量 `phi·(rho cp)_up`、面调和 kappa、仅 implicit Euler、热壁函数关）与 `energy{ pRgh true; }` 分层柱 p_rgh（按 s=x·ĝ 分层积分静水头，`buoyancyForce()` 返回 `f − G·ĝ`，app 写 `p/p_rgh/pHead`）；SIMPLE 新增 opt-in `momentumFloor`。`energyLowMach.unit` + `verify.energyStratifiedColumn`（ON 臂 36 步 converged、|U| 1.5e-14、p_rgh 6.9e-14、pHead 对解析 ≤1e-8·range；OFF 孪生臂 NOT converged 伪环流 9.0e-4）在册，611→613。边界：压-速耦合仍不可压投影；pRgh 仅分层柱 formulation（deviatoric 对弯曲浮力 O(h²)）；variableProperties 仅单测（liveFlash provider 无逐格 cp/kappa）。

**进展（§5.670，BRAPSTEP）**：P1-14 CAD 子项交付平面面片 STEP B-rep 导入 `chflow-3d-brep-import`（`BrepImport` 核模块：ISO 10303-21 解析、PLANE+LINE 的 `MANIFOLD_SOLID_BREP`、耳切三角化含凹多边形、`p/p_rgh/pHead` 无关的 ASCII STL 输出）；`verify.brepImport` 37 判据 + 15 拒收（单位立方 6 面/12 边/8 点/12 三角/vol 1/area 6、平移盒 vol 1.5、凹 L 棱柱 vol 3/area 14/20 三角、翻向约定 vol +1，输出 STL 经 stl-repair 全 closed/watertight；圆柱面/圆边/内环/偏面/复杂实体/悬空引用/断环/退化面/离 LINE/OPEN_SHELL/非 STEP + 4 字典门全拒收），在册 613→614。边界：平面子集 only（无曲面/孔/装配/单位换算），未接求解器网格生成。

**进展（§5.671，AMGLEDGER）**：P1-15 AMG 真加速比台账交付——`tests/run_amg_speedup_ledger.py` 生成同机两臂墙钟 TSV `tests/data/amg_speedup_ledger.tsv`（15360/61440/128000 单元 1 步 + 128000 单元 5 步，各 2 次重复），`verify.amgSpeedup` 体检台账（迭代比 0.106–0.165、墙钟加速 1.053–1.132×、setups==steps/reuses==0 诚实计数）并现场重跑 15360 两臂断言迭代比与解一致（Δp 1e-10、ΔU 3e-12）；在册 614→615。边界：单机同进程对照，小算例单次可互有胜负，跨步层次复用未做，并行 AMG 不在范围。

**进展（§5.672，MPIAMR）**：P1-16/P2 并行 AMR 交付 `chflow-3d-mpi-amr` + `verify.mpiAmr`（196 判据，2.1 s）：每 rank 只标自己 owned cell、权重 = 被选六面体子代数 24 / 未选 1，`MPI_Allgatherv` 汇总后全 rank 跑同一确定性 LPT，新 owner 不同的 cell 经 `MPI_Alltoallv` 真迁移并核算 `ownedAfter/weightAfter`；8×8×8 块半箱选择 np=2/4 不均衡比 **24 → 1**（moved 256/384，np=1 无迁移）；细化块与串行 poly-amr 逐字段一致（newCells 6400、volumeError 2.3e-13、minVolume 8.138e-5），细化网格重新分解后各 rank 局部聚合体积、partitionError ~2e-13；拒收 np>nCells / 缺块 / 空箱 / 未知键。在册 615→616。边界：细化算子仍 rank 0 集中执行后分发聚合（非并行细化算子）；迁移的是归属账目不是网格/场数据；权重为子 cell 数代理非墙钟。

**进展（§5.673 GUI 三项 + 真 dev 包实测 + §5.673b）**：`tests/check_gui_dict_coverage.py` 可复算审计 1D 顶级块 81 / GUI 整词覆盖 45（55.6%）/ 缺词 36（44.4%，脚本生成 `dictCoverage.js`，`gui.dictCoverage` 守漂移 + `dictCoverage.test.mjs` 4 条）；case 字典页「缺词面板」（汇总/过滤/插入 `word { }` 骨架/拒重复）；工具栏「▶ 并行」MPI 入口（`mpi_status` + `start_mpi_case`，1..6 rank，5 个 MPI 内核）——真实 dev 包首次真跑暴露 MPICH/OpenMPI 风味错配（退出 0 但自报 np 1 静默退化），修为优先读构建 `MPIEXEC_EXECUTABLE` 并加自报 np 校验；新主标签「批算·敏感性」（6 参数 × 当前对象 × 取值列表 → `run_case_texts` 并行批算 → 结果表 + |高−低|/|基准| 排序条形图）；`applySteadyScenario` 扩 `nodePressure/fluidMu/fluidRho`。真 dev 包实测：缺词面板 81/45/36 与 hydrateDeposit 插入；并行 np=2（openmpi-5.0.6）imbalBefore 24 → imbalAfter 1、movedOut 256、partitionError 2.9e-13；批算 4 算例全收敛（maxDp 基准 5254.65，管径 0.016→6732.91 +28.13%、0.024→6912.19 +31.54%，摆幅 31.5%）。在册 615→617；gui.unit 51、gui.frontend 327、gui.dom 36。边界：缺词仅空块骨架；敏感性一阶；MPI 入口只转发内核、不看结果场。

**进展（§5.674，K2）**：1D 稳态压力 Newton 新增 opt-in 行稀疏路径 `solve { sparseNewton true; }`（`src/1d/src/SparseSolve.h`：`SparseJac` 行 map + 稀疏高斯消元，同行平衡/部分主元；`evaluateHydraulic` 模板化，`solveSteadyNetworkImpl<Jac>` 分发，默认稠密路径逐字节不变）；`verify.steadySparseNewton` 实测 n=150 稠密/稀疏 stdout 去掉稀疏台账行后逐字节相同（51 迭代、residual 相同，`jacobianNnz=448 = n+2(n-1)` vs 稠密 22500），n=1200 `jacobianNnz=3594`（稠密满阵 1.44M，≥100× 存储差）且两路径输出相同，本机墙钟 2.18 s vs 2.89 s（≈1.33×，该算例线性代数非瓶颈）；`sparseNewton maybe` 报 `is not boolean`。在册 617→618。边界：仅稳态压力 Newton 主路径；其余稠密消元点未改；稀疏高斯消元非 AMD/ILU/GMRES，fill 随带宽增长。

**进展（§5.675，K1）**：cf_pvt 物性提供者下沉 cf3d 侧库 `cf3d_pvt`——`src/3d/apps/FluidProperties.h → src/3d/pvt/PvtProperties.h`、`fluidProperties.cpp → src/3d/pvt/PvtProperties.cpp`，新静态库 `cf3d_pvt`（PUBLIC cf3d cf_pvt；cf3d 本体仍不链 cf_pvt）；`apps/FluidProperties.h` 仅转发 include，simple/piso 不再各编一份；耦合块 `livePhases.cpp` 删除 `BlockPvtProperties` 改委托 `cf::loadProperties`，4 个 coupled app 链 `cf3d_pvt`；`verify.propertySink`（源码布局 + nm 符号 + fvm3dPvtDuct/coupledPvtBlock3d 输出 `rho 451.85233223 / nu 2.05848467379e-07` 双侧一致）；既有 pvt 3D 测试全绿。在册 618→619。边界：可压 app `RealGasEos.h` 与多相相臂未并入同一提供者；cf3d 核心仍不直接链 cf_pvt；VOF/EE 相物性路径未改。

**进展（§5.676，K6）**：`chflow-piso-foam` 新增 `checkpoint { prefix; every; restartFrom; }`——保存/恢复 U/p/phi/T/k/dissipation/nut/UPrevOld/dtPrev/adaptiveDt/t/step，校验 dimension/nCells/nFaces/ddt/energy/turbulence，带 aux 输运场的湍流模型响亮拒收；`RansModel::restoreTransportedFields` 新接口（含 `nut_`：实测只存 k/diss 会偏 4e-5）；`verify.pisoCheckpoint` 三族算例（startedChannel 200 步、turbulentChannel 102 步 k-ε、energyDecay 200 步）第 100 步切分续跑的物理输出行与连续运行逐字节相同；拒收 unknown key/every without prefix/empty block/non-integer every/ddt mismatch/mesh mismatch。在册 619→620。边界：仅 PISO；SIMPLE/VOF/可压/燃烧未接；诊断累加器/计数器不随文件保存；不校验模型参数；无 MPI 分域 checkpoint。

**进展（§5.677，台账）**：README 中英文按评审 §3 纠正过度声明（QUICK/NVD/WENO 仅重建/可压 app；CN 仅 scalarTransportApp；checkpoint 仅 1D+EE+PISO；变密度 PISO 非低马赫压力方程；`tests/external` 不存在；物性桥接说明 `cf3d_pvt`）；测试计数 617→620。K3/K4/K5/K7 与维度级剩余缺口未做，清单见 CHANGELOG §5.677。

**进展（§5.678，K3）**：PISO 动量臂 opt-in Crank–Nicolson theta 方法（`PisoControls.cnTheta` ∈[0.5,1.0]，`piso{ cnTheta; }`；`fvm::ddt + fvm::div(theta φ) + fvm::laplacian(theta ν,-1)` + `-(1-θ)(divOld+lapOld)` 显式旧时刻项，θ=1 与 Euler 逐位一致）；`ddtExceptions` 词表纳管 CrankNicolson；`FvMatrix::ddtScheme` 遇到 CN 响亮 `cfFatal`（不再静默降 Euler）。`verify.pisoCrankNicolson`：字节门（cnTheta 1 vs Euler 35 行仅 banner 差）、CN 阶 2.009/2.002 vs Euler 0.960/0.979、解析对照 CN 误差 1.25e-4 < Euler 4.72e-4、ddtExceptions 等价、6 条拒收。在册 620→621。边界：仅 PISO 动量臂；QUICK/NVD/WENO 仍走既有 5.495 分支；SIMPLE/EE/VOF/可压/湍流/能量未接 CN。

**进展（§5.679，K4）**：1D `sixEquation{implicitPV true; fullyCoupled true;}` 五排块 Newton 的 R5 能量残差接入分布进料温度源 `feedHeatK_*T - feedHeatW_` 与精确 T 对角列，删除「feed temperature conflicts with fullyCoupled」拒收；`verify.twoFluidFeedCoupled` 20 条（R5 逐帧 max 2.46e-8，去/反进料项 0.983/1.077，能量台账 7.18e-9，350 K 对无温度孪生覆盖格 +0.099~+0.155 K，250 K 冷进料反向 0.155 K，4 条拒收保持）。在册 621→622。边界：14 类拒收只放开进料温度 1 类；3D 单体鞍点仍按 FL7 不 ship。

**进展（§5.680，K7）**：3D `scalarTransportApp` 新 opt-in `objective{}` / `adjoint{}` / `uq{ samples; relativeStddev|stddev; seed; reportSamples; }`——`SparseMatrix transpose` + `fvMatrix::matrix/baseRhs` 访问器 + `UQ.h`（xorshift64*+Box–Muller、type-7 分位）；伴随 `A^T λ = e_objective` 得 `dJ/dD`，UQ 逐样本真重解。`verify.scalarAdjointUq` 26 条（dJ/dD 对中心差分 rel 8.7e-7；64 样本可复现、4 样本独立重解 0 差、Python 统计 0 差；10 条拒收；删块输出逐字节一致）。在册 622→623。边界：仅稳态线性标量方程（固定速度、扩散率单参数），非场级/形状伴随，无优化闭环/并行 UQ；外部实验真值仍缺（`tests/external` 不存在）。

**进展（§5.727，SEPTH 黑油 / 闪蒸 / 分离器热水力联立）**：`solveSteadyNetworkMonolithic` 认证解析域（单相表、无 live flash/分离器/EOS-JT）逐位不变；黑油、live flash、分离器行与 EOS-JT 行改走实测交叉块（`J_pp` 仍取共享单遍定律 `jpp`，`J_pt/J_tp/J_tt` 由同一 `eval(p,T)` 残差中心差分逐列实测，报告新增 `monolithicJacobian measured` 行，`J_pt` 非零不再致命而是入矩阵；单体压力映射复制 5.231 (H3) 派生出口节点，`eval` 补黑油到达质量流 `|fr.massRate|` 与分离器焓劈分支，`dpMoved` 与两层同门规则）。三条耦合路径共享 `separatorEnthalpySplit`：进料焓在 stage 温度劈给 `to`/`sepGasNode`（质量流为闪蒸液/气分劈），`separatorRowOf` 的 stage 温度改读 `thermalFromTemperature`（未耦合仍 datum），节点 T → 闪蒸 → 分劈 → 出口混合 → 节点 T 闭环。新增 checker `tests/check_thermal_coupled_domain.py`（`verify.thermalCoupledDomain`，32 条 + 3 拒收：解析台账不变、黑油/live flash/EOS-JT 单体与 Picard 同场、分离器三模式同场 + 独立重推出口混合温度 + 质量闭合 + stage 温度选择 + rs 随 stage 移动、3 条保留拒收）；更新 `check_thermal_monolithic.py` 三条拒收为接受、`check_steady_thermal_coupled.py` 分离器拒收为接受。在册 646→647。边界：恒物性单体仍拒收；EOS-JT 仅实测路径；实测交叉块为 FD 非闭式伴随。

**进展（§5.726，MSCHEMA GUI 与内核统一模型 Schema）**：新增 `gui/frontend/dist/modelSchema.js`（`PIPE_DEST`：模型字段 → `{block,key,kind}` 内核目的地，`block:null` 管平铺键 / 块路径 / `key:'<name>'` 名值；含 node/source/fluid/time 小节与顶层块表 `FLAT_PIPE_FIELDS`/`isFlatPipeField`/`destinationOf`）。`editor.js` 平铺循环按 schema 门控，点元字段只进各自顶层块（不再把 `jetNozzleArea`/`pcpCavityVolume`/`sepFeedRate` 等 88 个字段漏进 `pipes{}` 当内核不读的平铺键）；`workspace.js` 按 schema 回填 jetPumps/pcpPumps/plungerGasLifts/separators（嵌套 blackoil 剥层），解掉假平铺键的自洽漂移。checker `tests/check_gui_model_schema.py`（`verify.guiModelSchema`，12 条）：平铺键对 `network.cpp` `pd.<getter>`、块路径对 `getDict`/`section`、块内键对内核源、覆盖 ALL_DEVICE_FIELDS+20 个序列化器字段、真序列化器 14 份文本无点元泄漏、8 条变异拒收。gui.frontend 247/247；真内核射流泵 case 收敛（iterations=0 residual=0）；在册 645→646。边界：覆盖编辑模型↔字典映射，不含文本块编辑器的字段表；内核解析器未改。

**进展（§5.725，F19 参数扫描空值 / 非法值）**：旧解析 `Number('') === 0` 让空 token 被当 0 扫、非数值 token 被静默丢弃。新纯模块 `gui/frontend/dist/sweepValues.js`：`parseSweepValues`（空 token 是分隔符、非数值进 `invalid`）、`validateSweepValues`（空表、`pipeDiameter/pipeLength/dt/endTime` 严格正、日程/阀时间与 `closedK/scheduleOpenRate` 非负、`reportEvery` 正整数 ≥1）；`app.js runSweep` 在启动任何引擎进程前响亮报错。前端测试 246/246 全绿（F19 两条）。

**进展（§5.724，F16 三维等值线空白域）**：`rasterizeSliceField` 最近邻填充缺距离门控，非矩形截面切片把整个包围盒涂满、等值线画进空白角。修复：每个 item 的局部采样间距 = 到第二近不同平面邻居的距离（duplicates 沿法向堆叠不参算）；bin 到最近 item 距离 > `0.75 × 间距` 保持 NaN，`marchingSquares` 既有 NaN 单元跳过逻辑令等值线止于网格边界；单一不同位置无间距保持旧填充逐位不变。F16 圆形面片测试：包围盒角 NaN、有限 bin 与线段端点在圆盘 + 覆盖带内。前端 246/246 全绿。

**进展（§5.722，VALIDB 独立实验验证数据库）**：`tests/external/manifest.tsv`（10 列 tab：id/kind/path/rows/columns/delim/checker/sha256/source/license）登记 `nikuradse1933`（362 行 csv，`verify.externalNikuradse1933`）与 `wasp1994-10bar`（5 行 tsv，`tests/benchmarks/wasp10bar.tsv`，`verify.benchmarkWasp`）；`tests/external/README.md` 手册（纪律/格式/校验/新增步骤）。`tests/check_external_database.py`（`verify.externalDatabase`，15 条）：清单语法与唯一 id、数据集 sha256/行数/表头列名/字段数、溯源注释块含获取途径（URL/DOI/hdl/CORE/SOAR）且无 synthetic/TODO 占位词、checker 已在 tests/CMakeLists.txt 注册、11 类变异清单逐条拒收。随批修复 manifest BOM 致首行注释被当数据（checker 改 utf-8-sig 读）。在册 644→645。边界：只守登记与转录完整性，物理数字锚定在各数据集 checker；数据库 2 条。

**进展（§5.721，P1-1 VOF 动量分支接入 makeTurbulence 全族）**：`vofApp` 表面张力动量分支 opt-in `turbulence{}`——与 `chflow-piso-foam` 走同一 `solveTransientIncompressiblePiso`（每步 `correctTurbulence` 定价 `nuEffFace`），checkpoint 湍流模式（meta `"turbulence"` + k/dissipation/nut + restore 校验 + RSM auxField 拒收）与 pisoFoamApp 逐字段对齐；`properties{}`（离线 flash）+ `turbulence{}` 是合法组合（cf3d_pvt 单一层流源 + 湍流附加，无面黏性双计）。随批修复两处：①vofApp 动量分支补 `phi.correctBoundaryFlux(U)`（pisoFoamApp L501 既有行为——patch 通量先于湍流模型创建，首步 inlet 邻列对流贡献此前缺失）；②non-finite 守卫对无界面（alpha 均匀）case 的 `pOut=NaN` 误伤改为 hasInterface 门控 + continuityError 补位。**孪生锚**：alpha≡1（plane 域外）⇒ CSF 力恒 0 ⇒ 与 pisoFoamApp 逐位孪生——checker 从 vof case 程序化生成 piso deck，10 步后 U/p/phi/k/dissipation/nut 六数组文本逐位一致（二进制精确 dt 2^−13 消除 piso 末步 `endTime−t` 累计 1-ulp clamp；steps 1–9 在十进制 dt 下已逐位一致，如实记录）。`verify.vofTurbulence` 33 条（A/B 孪生、C 静止盒 uRef=0 平凡解、D split/continuous 重启 + meta 拒收、E 拒收集 velocity/film/RSM-aux/CN）；在册 643→644。边界（如实）：VOF 湍流是单流体 kinematic 动量上的 RANS，界面存在时的混合物封闭另议；可压 app（密度基 HLLC + 常量 μ）需密度加权 RANS 变体，留待专门小包。

**进展（§5.720，K7-2 外部真值入库 + 3D 流场冻结伴随/UQ）**：§5.680 的两个边界同时闭合。**3D 流场伴随**：`chflow-simple-foam` opt-in `objective{ cells; component x|y|z; }` + `adjoint{}`——SIMPLE 收敛不动点处组装冻结系统 `div(phi,U) − lap(ν,U) = −V grad(p)`（solveUError 台账 1.24e-5），伴随 `A^T λ = gradJ`（transpose + GMRES，残差 3.1e-11），`dJ/dν = λ^T(b_lap − A_lap·U)` 与 §5.680 同式；锚定冻结系统自身中心差分 rel 8.3e-7；全 SIMPLE 重收敛差分塌缩三量级（1.2e-3），两量分开成文不冒充一致。**UQ**：`uq{}` 逐样本扰动 ν 后重解冻结系统，64 样本 mean 在 3×SEM 带、stddev 对解析 |dJ/dν|·σ_ν 比 1.055、10% spread 倍增 2.09、同 seed 逐位复现；18 类响亮拒收（turbulence/energy/props/porous/rotatingFrame/force/pRgh/dt/pbm/未收敛/objective-uq 键全集/负样本 ν）。`verify.simpleAdjointUq` 43 条（零足迹/锚定/统计/拒收），算例 `tests/cases/simpleAdjointUq`。**外部真值**：`tests/external/nikuradse1933/nikuradse1933.csv` 362 行逐行溯源（NACA TM 1292 表 2–8 美国政府作品 → PMLB nikuradse_1 → Binous & Bellagi 交叉核对），`verify.externalNikuradse1933` 62 条：六组 r/k 完全粗糙平台 18 点以数据自身 λ 定价压降驱动 `chflow-1d-steady`，f 对实测 λ 最差 +3.40%/均值 +0.85%（Churchill k/3.7D 对 Nikuradse 2log(r/k)+1.74 已知偏移，如实记录不拟合），层流 64/Re 锚 1.7e-12；在册 641→643。边界：伴随只冻结动量行（φ、p 不微分，湍流/能量/物性臂拒收）；UQ 采样冻结系统重解非全 SIMPLE 重收敛；`tests/external` 仅此一份数据集。**随批修复（ASan 定位的存量缺陷）**：`verify.gasLiftPhysical` 间歇失败（10–60% 概率垃圾分配）——`gasLiftPhysical.cpp` 两处堆越界读：①`allocateForLambda` 的 `std::max<std::size_t>(0, bi−1)` 在 bi=0 时无符号下溢为 `SIZE_MAX` 读 `data()−8`；②`marginalOnCurve` 中央差分循环不 break 时停在 `i = size−1` 读 `q[size]`。分支守卫 + 循环条件收紧 + size==2 特例后 ASan 全净、基线逐位一致，checker 6 连跑全绿（修复前 3/6 失败）。

**进展（§5.681，K 系列剩余台账）**：K5 无并行 AMG/分布式压力解禁（`mpiPisoSolverApp` 仍拒 12 类物理），AMG 跨步 `reuses=0`，已有 scaling3d.tsv 单机 MPI 墙钟行；K6 checkpoint 仅 1D/EE/PISO（SIMPLE/VOF/可压/燃烧未接）；K7 外部真值（WASP 5 点外）仍缺、3D 伴随/UQ 仅 scalarTransport；K4 其余 13 类、维度级 P0/P1/P2 余项未动，清单见 CHANGELOG §5.681/§5.677。


**进展（§5.682，K6）**：`chflow-vof` 的 `surfaceTension{}` 动量分支新增顶层 `checkpoint { prefix; every; restartFrom; }`，保存/恢复 `alpha/U/p/phi/ddt/mass0/step/time`、backward-alpha 的 `alphaOldOld/dtAlpha/alphaBdf2/alphaSteps` 与 phaseChange 状态（`pcRate/pcGradAlpha/pcTransferred/pcExpansion/pcLimitedTotal`）；`film{}`/`velocity{}` 输运分支/`vofDpm{}` 带 checkpoint 响亮拒收；校验 `dimension/nCells/nFaces/ddt/mass0/step`。`verify.vofCheckpoint` 19 条：40×40 振荡液滴连续 20 步 vs 第 10 步切分续跑报告行逐字节一致（Euler 与 `ddtExceptions { alpha backward; }` 两路），8 条拒收。在册 623→624。边界：只覆盖 VOF 动量分支；可压 VOF/燃烧/SIMPLE/多相其余分支未接；无诊断累加器与 MPI 分域 checkpoint。


**进展（§5.683，K4）**：1D `fullyCoupled` 五排块接入 Peng–Robinson 真实气体压力 `p_PR(y,T,rhoG)`（块内 `TX`：精确 `dpdm/dpda` + `dpdT` 中心差分 `h=1e-5T`；理想气体默认分支逐位不变）；新增 `blackOil`/`composition coupledFlash`/`fluidZones` 三条显式拒收；`verify.twoFluidFullyCoupledRealGas` 15 条（独立 Python PR 报告压力 max rel 1.63e-12，理想公式差 13.3%；壁面加热 T 300→302.24 K、p 3.000→3.0266 MPa 随 PR 变化；PR/理想/浮点孪生；3 条拒收），旧 `verify.twoFluidFullyCoupled` 72 项同步更新全绿。在册 624→625。边界：块内组分冻结（不含 ∂p/∂y）、`dpdT` 为数值差分；blackOil/coupledFlash/fluidZones/相变/htc/formation/水合物/蜡/冻堵/鞍点仍未放开，3D 单体仍不 ship。

**进展（§5.684，K5）**：`chflow-3d-mpi-piso` 新增 `piso { pressurePreconditioner diag|amg; }`，`amg` 用每 rank owned 主子矩阵的聚合 AMG V-cycle 作分布式 CG 的块 Jacobi 预条件；`AmgPreconditioner::refreshValues` 支持同稀疏模式跨步刷新 Galerkin 算子与粗层分解；`verify.mpiPisoAmg` 1.4 s：np=1/2/4 下 cgIts diag 179 vs amg 5/25/65，builds=np、reuses=refreshes=4·np，amg 与 diag 场差 ≤9.6e-12，np 分解不变性 ≤1.3e-13，默认 diag 删键逐字节一致，非法词拒收。在册 625→626。边界：仅域内块 Jacobi AMG（无跨 rank 聚合/全局粗层）、仅 128 单元 started channel 迭代数佐证、串行 AMG 台账行为未改、MPI 12 类物理拒收未放开。

**进展（§5.685，P1 热-水力单体）**：`thermalCoupling mode monolithic` 壁面松弛/电壁源/可控 HX 行的 `J_tp` 改为确定性 `marchPvtPipe` 出口压力隐式微分 `dq/dpUp=-(∂pOut/∂pUp)/(∂pOut/∂q)`、`dq/dpLow=1/(∂pOut/∂q)`；热源行审计改中心差分（容差 5e-7 对应 bracket 噪声），无热源行逐位保持；march 出口非正绝对温度响亮 `cfFatal`。`verify.thermalMonolithic` 25 条接受 + 8 条拒收全绿，5 项热窄回归通过；在册 626。边界：setpoint 夹持拐点/EOS-JT/黑油/live-flash 仍拒收，其余 P0/P1/P2 大项未动。

**进展（§5.686，P1 3D）**：DPM `sizeDistribution model lognormal`（d50/σ_g 分层逆正态 CDF，独立 Python 复算 3.183e-12，σ_g<1 响亮拒收）；`wallFunctionFamily nonEquilibrium` Launder–Spalding 壁面函数接入 kEpsilon 场壁面层（四族均通过 `verify.p1DiagnosticsAcoustics`）。在册 ctest 仍 626（现有 checker 扩展覆盖，未新增测试名）。其余 P0/P1/P2 项未完成。

**进展（§5.687，P2 辐射）**：非灰/光谱辐射：`radiation{ bands{...} }` 多带 P1，逐带发射/黑壁按黑体分数 f_b 缩放并求和，独立解析 checker `verify.radiationP1Spectral` 通过（误差 329.9 O(dx²)，平衡 -1.32e-10，3 拒收；在册 ctest 627）。
**进展（§5.688，P0 声学泄压）**：`acoustics{ reliefWriteBack true; }` 仅在 `sixEquation{ writeBack true; }` + 开放压力释放端下允许：开放端外流声学速度 `uOut=max(sign*uVent,0)` 经 `dmG=dt*rhoG*(1-alpha)*uOut` 从 `gasMass_` 扣除，`alpha_` 按 `1-min(uOut*dt/dx,1)` 夹界回写；默认 false 逐位不变；缺 acoustics/缺 writeBack/`openEnd none` 三条响亮拒收。`verify.twoFluidSixEquation` 45 checks 全绿（末端压力 4.414085e6 → 3.747230e6 Pa、α 0.252257 → 0.260318）；在册 ctest 627。边界：只做气相泄压质量与持液率回写，未耦合能量/熵与液膜携带。
**进展（§5.689，P0 显式 CFL 自适应）**：`chflow-1d-twofluid` 的 `time{}` 新增 `cfl/dtMin/dtMax`：首步用声明 `dt`（按 dtMax/endTime 夹持），以后每步按共享 `holdupWaveSpeed()` 计算 `clamp(cfl*dx_min/max|dF/dalpha|, dtMin, dtMax)`，末步裁到 `endTime`；无 `cfl` 固定步长逐位不变；缺 cfl 带 dtMin/dtMax、非正 cfl、dtMin>dtMax 均拒收。`verify.twoFluidAdaptiveCfl` 17 条通过（dtMax 夹持 0.25→1.0→0.75、六方程末步 0.015、dtMin 0.1、5 条拒收），97 项 `twoFluid` 窄回归全绿；在册 ctest 628。边界：自适应只基于显式持液率信号速度（声学步仍走自身 CFL 拒收；implicitPV 返回 dtMax）。
**进展（§5.690，P0 fullyCoupled 拒收-1）**：解除 `fullyCoupled` 与 `saddlePoint` 的互斥拒收——五排块本就始终携带 live `p(alpha,mG,T)` 梯度列，`saddlePoint true` 作为逐位无操作接受且不重复打印声明行；`saddlePoint false` 不变。`verify.twoFluidFullyCoupled` 73 条（新增 true/false 逐位孪生）与真气体六个算例全绿。剩余 9 类 fullyCoupled 拒收（phaseThermal/htc/formation/hydrate+wax+freezeout/blackOil/coupledFlash/fluidZones/非隐式 massTransfer）仍在。
**进展（§5.691，P0 fullyCoupled 拒收-2）**：`massTransfer implicit false` 纳入五排块：用 `tauEff=tau+dt` 的同一线性源 `Gamma`（含精确 α/mG 列与 R5 潜热），`massTransferStep` 对 fullyCoupled 跳过避免二次计入；独立复算残差最大 5.892e-10，负控 no_mt/no_latent 均显著失败。`verify.twoFluidFullyCoupled` 81 条通过；`massTransfer momentum true` 仍需 implicit true。

**进展（§5.692，P0 fullyCoupled 拒收-3）**：接受 `thermal htc{}`：`refreshFilmCoefficients()` 从输运后状态刷新膜系数并作为该步壁面割线冻结（与 thermalStep 共用），R5 壁面换热走 `wallConductancePerLength` 串联阻力；独立核对 qWall 与 htc/壁面串联和一致（888.794679603 W），轨迹较常量壁面系数改变。81 条与 97 项 twoFluid 全绿；边界：膜系数不随 Newton 迭代求导。剩余 6 类 fullyCoupled 拒收：phaseThermal/formation/hydrate+wax+freezeout/blackOil/coupledFlash/fluidZones。
**进展（§5.693，P0 fullyCoupled 拒收-4）**：接受无 `coupledFlash true` 的组分 `fluidZones{}`：两区 Light/Heavy 初始组分分别进入 `realGasCellY`/`compRhoL` 定价的 PR 闭包；实测 4 步 5 帧 fcp，末帧两区 rL `616.1 vs 613.3 kg/m3`、y0 明显不同；某区 `coupledFlash true` 仍拒收。`verify.twoFluidFullyCoupled` 86 条通过。剩余 5 类 fullyCoupled 拒收：phaseThermal/formation/hydrate+wax+freezeout/blackOil/coupledFlash。
**进展（§5.694，P0 fullyCoupled 拒收-5）**：接受 `blackOil`（含 `relaxation`），五排块压力分支在迭代点按逆黑油 EOS `p(alpha,mG,T)` 定价并含 `dp/da/dp/dm/dp/dT` 列；冻结液相密度与平衡溶解气份额在 `Xc` 求值，溶解气点交换以 `tauEff=relaxation+dt` 进 R3/R4，`blackOilStep` 对 fullyCoupled 跳过避免双计；独立 checker 五排回放残差 max 9.163e-11、`no_bo` 负控 R3/R4 3.2e-4/1.7e-1、报告 `bo/rs/rL` 对独立关联式 3.7e-13/3.3e-12/3.3e-13，`relaxation 0/4` 孪生轨迹分离；`verify.twoFluidFullyCoupled` 92 条、真气体新增接受臂、97 项 twoFluid 全绿。剩余 4 类 fullyCoupled 拒收：phaseThermal/formation/hydrate+wax+freezeout/coupledFlash。
**进展（§5.695，P0 fullyCoupled 拒收-6）**：接受 `formation{}`：五排块 R5 壁面温度取岩壁顶节点 `formT_[i][0]`（与分块 `thermalStep` 的滞后一致），提交后 `formationStep(dt)` 用已提交 T 推进径向岩层并刷新 `wallHeatRate_`。独立 checker 以上一帧岩顶回放五排残差 max 5.789e-10、报告 `qWall=8480.98 W` 对新岩顶串联和一致、岩顶离 310 K 初始值移动且轨迹异于恒壁温孪生；`verify.twoFluidFullyCoupled` 96 条。剩余 3 类 fullyCoupled 拒收：phaseThermal/hydrate+wax+freezeout/coupledFlash。
**进展（§5.696，P0 fullyCoupled 拒收-7）**：接受 `hydrate{}` / `wax{}` / `freezeout{}`：块前在旧 committed 态冻结局部反应增量（hydrate 生长/分解、wax 析出/溶解、freezeout 凝固/溶解），hydrate 气相汇 `gasContent*alpha*dh*dx` 进 R4、三支潜热 `-L*alpha*dw*area*dx/dt` 进 R5；提交并 `implicitContentTransport` 后 `applyFrozenReactionStores()` 把冻结增量加到已输运 store（clamp），后置 `hydrateStep/waxStep/freezeoutStep` 在 fullyCoupled 上跳过避免双计。独立 checker 按上一帧状态回放五排残差：hydrate max 5.695e-11（no_react 负控 R4/R5 1.723e-1/9.835e-1）、wax max 6.083e-10（no_react R5 4.528e-2）、freezeout max 5.895e-10（no_react R5 4.416e-2），三支 store 均移动 >1e-6 且轨迹异于无反应臂；`verify.twoFluidFullyCoupled` 108 条、真气体 checker 与 97 项 twoFluid ctest 全绿。剩余 2 类 fullyCoupled 拒收：phaseThermal、coupledFlash（含分区 coupledFlash）；反应增量为一步滞后 operator split。
**进展（§5.697，P0 fullyCoupled 拒收-8）**：接受 `composition coupledFlash true` 与 `fluidZones` 分区 `coupledFlash true`：块内压力按 `coupledFlashAtRho` 固定点 `p_PR(rho,T,y*(rho,T))` 现场求解，`dp/dm`、`dp/dalpha` 为耦合映象密度中心差分、`dp/dT` 为温度中心差分（暖启动 y 携带 dy/drho、dy/dT 响应）；lagged PR 与分区覆盖共用 per-cell 分支，删除 case-level/分区拒收门。真气体 checker 两相高密度甲烷/丙烷臂：报告压力对独立 PR(y_reported) 最大相对误差 1.659e-11、气相组成离开 z 0.211、对 lagged z PR 压力差 36.0%，`coupledFlash false` 与删键逐字节一致、split 孪生 t=0 一致且轨迹异于全耦合；主 checker 分区 `coupledFlash true` 接受并 5 帧 fcp/轨迹异于分区 lagged 孪生。`verify.twoFluidFullyCoupled` 109 条、`verify.twoFluidFullyCoupledRealGas` 25 条、97 项 twoFluid ctest 全绿。剩余 1 类 fullyCoupled 拒收：phaseThermal。

**进展（§5.698，P2 GUI 缺词清零）**：36 个 1D 顶层字典块补结构化 GUI 目录 `dictBlocksExtra.js`（标签/内核位置/最小 opt-in 模板）并接入缺词面板过滤与「插入模板」；缺词面板保留插入骨架、拒重复路径。`check_gui_dict_coverage.py` 实测 total 81 / covered 81 / missing 0（0.0%，原 45/81 缺 36）；`gui.unit`、`gui.build`、`gui.frontend`、`gui.dictCoverage` 全绿。边界：模板为最小骨架，字段仍由内核解析器拒收；72 二进制无面板与仅 macOS ad-hoc 打包未动。

**进展（§5.699，P1 fluidZones×compositionTracking）**：`steadyNetwork` 将 `fluidZones{}` 与 `compositionTracking{}` 组合：分区保留各自组分基准流体与生成器（`fluidZoneFluids`/`fluidZoneEngines`），每行带自己的基准组成与引擎（未分区用网络基准，分区行用分区文件），节点按摩尔流量加权混合，行按其上游节点组成用本分区引擎重定价；解析期对非组分分区、组分数量/顺序不一致、温度/相规则/liveFlash 路线不同响亮拒收；`compositionTable` 改为打印各分区自己的压力网格（`pipeZoneP`）。checker 新增双进料双分区臂：R1/R2 带 Dirichlet 进料，J 按摩尔流量混合，R3/R4 携带混合组成并在 Light 4 点/Dense 5 点网格上对独立 PR76+LBC 复算闭合（130 条 PVTZONE 判据通过）；纯 fluidZones 孪生无 composition 行/表，组成追踪使水力移动；`verify.networkCompositionTracking`、`networkCompositionLiveFlash`、`networkFluidZones`、`networkFluidZoneLiveFlash` 全绿。边界：分区须同组分集/温度/相规则/liveFlash 路线，非组分分区在 compositionTracking 下仍拒收。

**进展（§5.700，P1 soot）**：新增 `SootKernel.h` 两方程乙酰基 soot 核（m/N，声明动力学常数，RK4）与点元 app `chflow-3d-soot`；`combustionApp` 新增 opt-in `soot{}` 场级后处理（逐单元在已求解 T 上积分，VTK 输出 sootMass/sootVolumeFraction/sootNumber，无 soot{} 旧行逐字节不变；无 thermal 拒收）。独立 checker：`verify.soot` 31 判据（独立 RK4 + 成核/生长/氧化闭式极限 + 6 拒收）；`verify.combustionSoot` 24 判据（40 单元独立复算 max rel 4.4e-12、汇总账本、点核交叉、删块旧行逐字节一致、7 拒收）。既有 5 项燃烧验证全绿；ctest 在册 +2（→630）。边界：单分散球形两方程点核/燃烧 T 后处理，非 3D 输运 soot 组分，无 coagulation/多分散/双向辐射耦合，动力学常数需案例声明。

**进展（§5.701，P1 CAD 曲面 B-rep）**：`brepImport` 从纯平面扩展到完整圆边 + 同轴圆柱面：`CIRCLE` 盖面按弦高 `tol` 离散多边形复用耳切；`CYLINDRICAL_SURFACE` 两侧圆边界间生成 `2N` 三角面并遵守 face sameSense；输出新增 `curved planarFaces/cylindricalFaces/circleEdges` 行（仅曲面时打印），纯平面旧行不变。`verify.brepImport` 新增 F 圆柱（r=1,h=2,tol=0.05,N=10：3 面/4 边/2 顶点/36 三角形/20 点，体积 5.87785252292、面积 18.2385322979 对独立闭式，stl-repair closed/watertight），拒收臂改锥面/椭圆边并新增部分圆弧；A–D 与其余拒收全绿。边界：完整圆弧/整圆柱面子集，无部分圆弧/锥球环面/NURBS/带孔盖面/装配体/体网格接线。

**进展（§5.702，P2 GUI 全引擎面板）**：新增 Rust `all_engines()`（扫描随包 Resources/bin + build/src 的 106 个 `chflow-*`，分类/去重/去 `.exe`）与 `run_engine_text()`（任意二进制+当前字典原文运行，返回 stdout/stderr/exit/耗时）；新增 `enginePanel.js` 纯函数与“全部引擎”标签页（过滤/逐条列表/路径/运行输出）。验证：Rust 52 passed（含扫描单测）、前端 253 passed、DOM 37 passed（第 35 条：106 行 → 过滤 soot → 运行 → 输出/调用参数；旧用例 2/33 同步为 13 标签与 81/81 全覆盖）。边界：通用运行入口，非 72 个逐二进制定制表单；只列已构建/随包二进制。

**进展（§5.703，P1 工业规模注册算例）**：新增 `tests/cases/industrialDuct/case.dict`（200×100×50=1,000,000 单元直管，dt=endTime=0.02，1 PISO 步）与 `tests/check_industrial_duct.py`，注册为 `verify.industrialDuct`（TIMEOUT 300）。实测约 32.6 s / 3.3 GB：cells 1,000,000、内部面 2,965,000、总面 3,035,000、6 patches/0 periodic、体积 0.25；uMax 0.0501408、worstContinuity 6.437e-12、correctors 1；压力 2.418e-6..1.441e-3 且 span 1.438e-3；profile ny=100 均匀中心且 u 0.04952..0.05007；无 nan/inf。边界：工业规模网格+单步 PISO 验收，非全耦合多物理装置算例、不替代 10 步性能台账。

**进展（§5.704，P1 CAD 曲面 B-rep 续）**：`brepImport` 支持部分圆弧（平面盖面任意弧 + 圆柱侧面同角区间部分弧）与 `CONICAL_SURFACE`（`r(s)=baseRadius+s*tan(semiAngle)`，锥面斜母线缝边中点校验）。`verify.brepImport` 新增 G 半圆 D 形棱柱（N=5，4 面/6 边/8 顶点/20 三角，体积 1.46946313073、面积 8.02909620521，stl-repair closed）与 H 锥台 r=1..1.01（N=10，3 面/36 三角，体积 2.96841348829、面积 12.1484474274，stl-repair closed）；原 A–F 与拒收（球面/椭圆等）全绿。边界：球/环面/NURBS/内环孔/装配体/体网格未做；锥度大于约 1% 时上下盖与侧面分段数不同会留 T 形接缝。

**进展（§5.705，P1 CAD 曲面 B-rep 续）**：`brepImport` 支持平面带孔面（`FACE_INNER_BOUND` 任意内环、桥接 + 耳切；校验孔越界/重叠/off-plane）。`verify.brepImport` 新增 I 2×2×1 方板 r=0.5 圆通孔（N=7，7 面/16 边/12 顶点/44 三角/22 点，体积 3.31589745284、面积 17.6689810795，stl-repair closed），E3 改为孔越界拒收；A–H 与原拒收臂全绿。边界：仅平面内环，曲面内环/装配体/球环面/NURBS/体网格未做。

**进展（§5.706，P1 CAD B-rep 续）**：注册多实体验收 J：同 STEP 两个分离单位立方体 → `solids 2/12 面/24 边/16 顶点/24 三角/16 点`，体积 2、面积 12、stl-repair closed；未解析 STEP 产品结构装配变换（仅多 BREP 原坐标导入）。

**进展（§5.707，P1 CAD 曲面 B-rep 续）**：支持无边界闭合 `SPHERICAL_SURFACE` / `TOROIDAL_SURFACE`（新增 `sphericalFaces/toroidalFaces` 计数与 `closedSurface` 报告行）；球面 UV 细分、环面双参数细分，拒收带边界球/环面与 `minor>=major`。`verify.brepImport` 新增 K 整球 R=1（5×10，80 三角/42 点，area 11.5587833923、vol 3.54437836813，stl-repair closed）与 L 环面 R=1,r=.25（12×5，120 三角/60 点，area 8.97303133022、vol 0.891615484027，stl-repair closed），E1–E14 拒收全绿。边界：仅无边界整球/环面，未做裁剪曲面/NURBS/装配变换/体网格。

**进展（§5.708，P1 CAD 曲面 B-rep 续）**：支持单圆边界 `SPHERICAL_SURFACE` 球冠/半球（球轴/圆面/半径校验，绕向决定南北冠，经向弦高分段、纬向与平面圆盘同分段）；带边界环面仍拒收。`verify.brepImport` 新增 M 北半球 R=1（2 面/1 边/1 顶点/58 三角/31 点，面积 8.80985222187、体积 1.82803702125，stl-repair closed）。边界：球带/双圆边界、部分环面、NURBS/旋转拉伸/偏移曲面、曲面内环、装配变换、体网格未做。

**进展（§5.709，P1 CAD 曲面 B-rep 续）**：注册 N 南北双球冠共享赤道边闭合球体（2 面/1 边/1 顶点/100 三角/52 点，面积 11.7418519208、体积 3.65607404249，stl-repair closed），验证南冠绕向分支；A–N 与 E1–E14 全绿。边界：球带/部分环面/NURBS/旋转拉伸偏移曲面/曲面内环/装配变换/体网格未做。


**进展（§5.710，P1 CAD 曲面 B-rep 续）**：支持双圆边界 `SPHERICAL_SURFACE` 球带（同轴、同角度帧、同边界分段校验；经向弦高分段），与上下平面圆盘共享圆边闭合。`verify.brepImport` 新增 O `R=1, z=−0.5..0.5`（1/3/2/2/56 三角/30 点，面积 10.3590152703、体积 2.56276858661，stl-repair closed/watertight）与 E15 同纬拒收；A–O、E1–E15 全绿。边界：非对称站位两圆分段数不同仍拒收，部分环面/NURBS/旋转拉伸偏移曲面/曲面内环/装配变换/体网格未做。
**进展（§5.711，K2/K3）**：1D 稳态压力 Newton 行稀疏路径升为默认（`solve { sparseNewton false; }` 可选回稠密；仅显式声明 `sparseNewton` 时打印 `solver=... jacobianNnz=...` 台账行，未声明 case 逐字节不变）；n=3000 本机墙钟默认 sparse 5.1852 s、explicit sparse 5.4797 s、explicit dense 10.7813 s，`jacobianNnz=8994` vs 稠密 9,000,000 项，三路轨迹逐字节一致（`steadySparseLedger.py/.tsv` 记录 n=150/600/1200/3000 台账）。能量方程新增 opt-in Crank–Nicolson theta 分裂（`energy { cnTheta; }` ∈[0.5,1.0]；`schemes { ddt CrankNicolson; }` 时 `oldEqn.applyOperator({oldT}, lOld)` 显式求旧时刻空间算子，θ=1 与 Euler assembly 逐位一致；`phaseChange` 焓投影与 CN<1 拒收），`verify.energyCrankNicolson` 解析特征值放大因子与阶数验收；`verify.steadySparseNewton` 同步适配默认 sparse。在册 ctest +1（`verify.energyCrankNicolson`，631→632）。边界：稀疏路径仅稳态压力 Newton 主路径、能量 CN 不走 `beginCnSplit` 且不含相变焓投影。

**进展（§5.712，K3-2）**：统一 Crank–Nicolson theta 分裂下沉 `fvMatrix` / `fvm::ddtScheme`：`Schemes::cnTheta` ∈[0.5,1.0]，`fvm::ddtScheme` 遇 `CrankNicolson` 先加全权 unsteady 对角再 `beginCnSplit`，`fvMatrix::assemble()` 以 `(A_u+θA_s)x=rhs_u+θrhs_s−(1−θ)L(xOld)` 变换同一矩阵与 correctors，`applyOperator()` 暴露 `A*x−rhs`；`ddtExceptions` 同步纳管。真实消费方：湍流全族（k/ε/ω/ν̃/RSM/γ-Reθ）、VOF 代数 alpha、空化 alpha、Euler–Euler alpha 与湍流输运、SIMPLE 瞬态动量（solver 层）。VOF app 接受 CN 并拒收 geometric PLIC + CN<1；EE app 接受 `Euler | backward | CrankNicolson` 并统一湍流输运文案。`cnUnified.unit`（余弦特征模放大因子、二阶收敛、θ=1 与 Euler 等价、SIMPLE solver 层 CN、越界拒收）+ `verify.cnUnifiedApps`（PISO 湍流 / VOF / EE 三族 θ=1 字节门、θ=0.5 改轨迹、非法 θ 拒收）在册 ctest +2（`cnUnified.unit`、`verify.cnUnifiedApps`，632→634）。边界：PISO 动量仍走 §5.678 独立 CN 实现且保留特性拒收；SIMPLE app 层时间臂尚未打通（§5.714 补齐）；能量方程维持独立旧空间算子实现。

**进展（§5.713，K5）**：`chflow-3d-mpi-piso` 新增 opt-in `timing { enabled; file; }`（默认无块逐字节不变，`enabled false` 为显式关）：分阶段 rank-local wall clock `momentum`（含 GS 域迭代但剔除其内部 halo）、`poisson`（assembly + AMG 建/刷新 + CG）、`cg`（CG 子集）、`halo`（Sendrecv/Allreduce 交换）、`wall`（求解循环总墙钟），rank 0 `MPI_Gather` 后写 `<dumpbase>_timing_np<N>.tsv`（逐 rank / SUM / MAX 行）并打印一行全局摘要。`verify.mpiPisoTiming` 38 条：默认字节门、np=1/2/4 diag 与 amg 的 SUM/MAX 一致性、正相位与 cg≤poisson、相位和≤wall、timed 与 untimed 场逐字节一致、`file` 覆盖与非法键/非布尔 `enabled` 拒收；台账 `tests/benchmarks/mpiPisoTiming.tsv` 记录 np=1/2/4 diag/amg 的 CG 迭代与分相位墙钟（本机 wall 0.0017–0.0208 s，load balance MAX/(SUM/np) 1.000–1.010）。在册 ctest +1（→635）。边界：仅求解循环墙钟（不含 dumps/场 gather）、AMG 仍为域内块 Jacobi（无跨 rank 聚合/全局粗层）、MPI 12 类物理拒收未放开。

**进展（§5.714，K3-3）**：`chflow-simple-foam` 打通 app 层瞬态动量臂 `simple { dt; }`：从播种速度快照 `uOld` 起做一步隐式动量（Euler 或统一 CN theta 分裂），由 SIMPLE 压力循环收敛该步；无 `dt` 时稳态路径逐字节不变（即便 `schemes { ddt CrankNicolson; }` 亦不组装 ddt 对角）。`dt` 与湍流/能量耦合、非正/非有限 `dt`、非 `Euler|CrankNicolson` 的 U 格式响亮拒收；`eulerEuler.cpp` 湍流输运拒收文案同步为 `schemes.ddtFor("alpha")` 的真实语义。`verify.simpleTransientCn` 10 条：稳态字节门、θ=1 与 Euler VTU 逐字节一致、θ=0.5/0.75 改轨迹且 Umax 随 θ 单调（0.10008 < 0.109145 < 0.115392）、5 条拒收；28 项 SIMPLE/PISO/VOF/EE/湍流/AMG/MPI/CN/sparse 窄回归全绿。在册 ctest +1（→636）。边界：SIMPLE app 只做单步瞬态动量且排除湍流/能量，非完整瞬态 SIMPLE 时间推进；多步耦合瞬态走 PISO。

**进展（§5.718，P0-1b 分布式 kEpsilon）**：`mpiPisoSolverApp.cpp` + `mpiTurbulence.h` 解禁 opt-in `turbulence{ model kEpsilon; }`：串行 correctTurbulence 逐步顺序（应变率 Gauss linear 梯度 → 逐 owned 壁面律壁层 → k/eps 隐式破坏输运 → 壁面平衡 → nut 更新 → 逐面调和 nutFace/nuEffFace），动量扩散逐面 `nu + harmonic(nut)`，缺省逐字节不变。np=1/2/4 聚合场 p ≤ 2.5e-9 / k ≤ 4.3e-11 / eps ≤ 1.1e-9 / nut ≤ 6.5e-13，逐壁面格 nut=κ·uTau·y 相对误差 ≤ 5.1e-14，halo 槽逐位一致；5 类拒收（模型族/wallFunction false/energy+turbulence/未知键/其余物理）。`verify.mpiPisoTurbulence` 26 条，在册 ctest +1（→640）。边界：湍流族其余模型、wallFunction false、能量-湍流耦合未落地。

**进展（§5.717，P1-5 checkpoint 全覆盖）**：新增共享 `caseCheckpoint.h`（统一 `checkpoint{ prefix; every; restartFrom; }` 语法与维度/网格/app 头校验）；`chflow-3d-compressible` 显式与隐式两臂保存守恒量/物种/时间历史，`chflow-coupled-1d3d-transient` 的 checkpoint 携带 1D 已提交状态 + 已装接口系数（仅耦合边）+ 流向符号 + 集总热节点 + **接口残差历史 `interfaceR`（恢复后回装 `setCoupledResistance`）** + 每 block 暖启动场 `U/p/phi` 与非定常历史（`ICoupledElement::saveState/restoreState`）。含湍流/能量/相场/可压 block、`accelerate`、多网络 checkpoint 响亮拒收。`verify.checkpointSplit` 27 条：Sod 与瞬态耦合整程/存档/断点重启三支最终场逐位相同、存档不扰动轨迹、5 类坏语法拒绝。稳态类 app（燃烧/CHT/DPM/辐射/p1）无时间轨迹、checkpoint 不适用（如实登记）。在册 ctest +1（→639）。

**进展（§5.716，P0-1 分布式能量首批）**：`mpiPisoSolverApp.cpp` 解禁 opt-in `energy{}`，参数经 `EnergyProps::fromCase` 与串行对齐；分布式实现为常物性对流-扩散（`scalarTransportSolve`：上风 + 面扩散 + volScalarField::linearise 热边界 + GS 域外迭代），Boussinesq 浮力按格回灌动量；`T` 进 halo 交换与 `flow_np<N>.dat` 第 9 列，无 `energy{}` 时 stdout/8 列场逐字节不变。变物性、可变密度浮力、`pRgh`、相变、黏性/湍流耗散与未知热边界响亮拒收。`verify.mpiPisoEnergy` 77 条：np=1/2/4 场差 ≤4.47e-9 K，余弦衰减模态与离散 Neumann Laplacian 解析因子误差 ≤2.33e-12 K、均值守恒 ≤1e-9，加热槽道热通量与浮力反馈可测，缺省字节门与 8 条拒收通过。并行台账 `scaling3d.py` 新增 `--mpi-precond/--mpi-kind/--append-mpi`，实测 128k 单元 8 rank 墙钟 diag 1.189×、gamg 0.322×（rank 0 汇总广播成本），诚实记录于 `tests/benchmarks/scaling3d.tsv`。在册 ctest +1（→638）。边界：MPI 湍流、多孔与 GPU 仍未落地，gamg 工业扩展需分布式粗层重构。

**进展（§5.715，K5 跨 rank 聚合 AMG + 全局粗层）**：`src/3d/include/cf/fvm/AmgKernel.h` 抽出串行 AMG 公共核（`strongGraph/aggregate/galerkin/csrInvDiag/gsSweep/denseCholesky/denseSolve/fromCSR`，串行 `amgPreconditioner.cpp` 改为委托，行为逐位不变）；新增 MPI app 侧 `src/3d/apps/mpiGlobalAmg.h` 与 `piso { pressurePreconditioner diag|amg|gamg; }`。`gamg` 每步由 rank 0 `MPI_Gatherv` 汇总细层全局 CSR，界面优先播种（32 个跨 rank 聚合 @np=2/4）建**单一全局聚合层次**并广播；细层对称 damped Jacobi + 真 halo 交换，`MPI_Allreduce` 限制到全局聚合，粗层按全局聚合区间分布 lexicographic SGS + `MPI_Allgatherv`（粗算子各 rank 复制），**全局最粗层稠密 Cholesky 直接解**（Neumann 零空间加 pivot floor）。`verify.mpiPisoGamg` 24 条：1024 单元槽道 np=1/2/4 三臂收敛，CG 迭代 gamg 116/120/123（比 1.06）vs 域内 amg 100/185/205 vs diag 494/494/495；层次证据 builds=1/reuses=4/broadcasts=5/levels=4/coarsestSize 68→66 与 np 无关、跨 rank 聚合 0/32/32；gamg vs diag 场差 ≤1.25e-10、np 分解不变性 ≤4.63e-11；128 单元直接全局粗层孪生 levels=2/coarsestSize=128/cgIts=5 三 rank 一致；非法词拒收。`verify.mpiPisoTiming` 扩至 53 条并纳入 gamg 相位台账（`tests/benchmarks/mpiPisoTiming.tsv`），新增 `tests/benchmarks/mpiPisoGamg.tsv`。在册 ctest +1（→637）。边界：粗层算子各 rank 复制、层次构建/广播在 rank 0（小网格上每次组装的广播成本高于收益，见 timing 台账）；MPI 12 类物理拒收未放开；无 GPU 实机验证。
