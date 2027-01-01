# ChuanFlow · 川流

**一体化多相流仿真开源内核：一维稳态管网生产系统 + 一维瞬态多相流动保障 + 通用三维多相 CFD + 原生 1D ↔ 3D 联合仿真——同一份 case 字典，同一套物性真相源。**

[![License](https://img.shields.io/badge/license-Apache--2.0-blue.svg)](LICENSE)
[![C++20](https://img.shields.io/badge/C%2B%2B-20-blue)]()
[![回归](https://img.shields.io/badge/regression-620%2F620-brightgreen)](CHANGELOG.md)

🌐 [English](README.md) · **简体中文** · [开发日志 §5.1–§5.659](CHANGELOG.md)

**定位**：集成**一维稳态管网生产系统（能力对标 Pipesim）**、**一维瞬态多相流动保障（对标
OLGA：段塞流、水合物、启停瞬态）**、**通用三维多相 CFD（非结构有限体积 + VOF/PLIC +
Euler-Euler + kE/SST/LES/DES/RSM 完整湍流族，能力形态对标 Fluent）**，支持 1D ↔ 3D 耦合，
面向油气集输、井筒生产、能源装备多相流场景。模块完整度**以仓库实测为准**，不以宣传口径为准。

> **成熟度声明**：单人维护的 `0.1.0` 预发布版本，属**研究 / 中试级**能力矩阵。仓库内**只有
> 一组**族外实测数据（WASP 18.5 km 管线 5 个压降点），与 Pipesim / OLGA / Fluent **无任何案列
> 对算**。下面每一条能力要么可被在册测试复现，要么写进[已知差距](#已知差距)。

---

## 目录

- [设计主张](#设计主张)
- [能力清单](#能力清单)
- [架构与依赖纪律](#架构与依赖纪律)
- [构建](#构建)
- [快速上手](#快速上手)
- [case 字典格式](#case-字典格式)
- [四种入口](#四种入口)
- [测试与工程纪律](#测试与工程纪律)
- [性能台账](#性能台账)
- [验证状态](#验证状态)
- [已知差距](#已知差距)
- [目录结构](#目录结构)
- [参与贡献](#参与贡献)
- [文档索引](#文档索引)
- [免责、许可、引用](#免责许可引用)

---

## 设计主张

1. **一个求解器家族、四种定位**。集输管网、井筒瞬态、三维分离器、1D/3D 混合模型共用同一
   可执行家族与同一声明式 case 字典，不做跨软件搬数。
2. **流体物理单一真相源**。闪蒸、EOS 路由、关联式集中在 `src/pvt`，1D / 3D / 耦合都复用它，
   而不是各写一遍。
3. **增量必须可自证**。每个新键位默认逐字节不变，且必须配一个**独立重推**的 checker——从
   case 自己重算物理量（闭式解、守恒恒等式、独立数值方法），而不是给上周的输出做 diff。
4. **越界就大声拒收**。超出适用域（雷诺数带外、相数不支持、界面非共形、缺闭合式）内核
   fatal 报错并给出理由；拒收路径本身是断言项。

---

## 能力清单

### 一维稳态管网（对标 Pipesim）

- **水力**：Churchill 摩擦（光滑/粗糙）+ **24 族发表持液率关联式**逐管可选
  （`beggsBrill`、`hagedornBrown`、`dunsRos`、`orkiszewski`、`gray`、`ansari`、
  `mukherjeeBrill`、`lockhartMartinelli`、`taitelDukler`、`govierAziz`、`eaton`、`olgasSteady`、
  `tuffpSteady`、`noSlip` …），并有**正交流型图轴**（7 张图）与人工锁型 `flowPattern`。
- **几何**：圆管、同心/**偏心**环空、矩形导管、分段起伏、测斜井轨迹 `survey{ md; inclination; }`。
- **流变**：Metzner–Reed 广义牛顿、幂律、Bingham、Herschel–Bulkley；层流用精确解
  （Buckingham / 剖面积分 / Fredrickson–Bird / 矩形 Fourier 级数），湍流按 Wilson–Thomas 重定价，
  另有屈服静止闩锁、凝胶强度与亚阈值蠕变（重启压差可读）。
- **设备**：离心泵 / ESP / 多相泵特性曲线（转速、级数、黏度密度修正）、螺杆泵、压缩机、透平、
  冷却器加热器、JT 阀、**严格两相嘴流（Perkins / Sachdeva 真实相劈）**、气举阀（波纹管力平衡 +
  等熵喷嘴、MAP 表、阀动力学）、喷射泵、柱塞气举、有杆泵（井下示功图）、分离器/容器/除雾器、
  井下安全阀、泄压装置。
- **节点分析**：IPR（linear / Vogel / Jones / Fetkovich / 复合）× VLP（稳态或瞬态管柱）、脱气
  自喷求解、井控状态（气侵、井涌、循环漏失、关井恢复 SIDPP/TCVP）、气举工作图与配气优化。
- **网络工具**：环/枝拓扑分析（Kirchhoff 恒等式可断言）、瞬态物料平衡与 line-pack 记账、
  网络平差、递减与排产预测（含经济极限）、管网优化与自动历史拟合（解析伴随梯度）。
- **流动保障（稳态）**：蜡/沥青质/结垢/砂剖面与清管报表、冲蚀与水合物风险线、泄漏清点与示踪。

### 一维瞬态流动保障（对标 OLGA）

- **模型**：漂移流与双流体闭合、可选**独立水相动量**（`waterPhase{}`，三相六方程路线）、
  瞬态黑油与多组分闪蒸路径（温压双向耦合）、对数密度（Compressible-OLGA 路线）、非线性压力波
  与声学模式（含分布式动量/声学回馈）。
- **段塞**：机理化迁移速度 + 分层与塞体沿程迁移、地形致段塞起始/释放（`terrain{}`）、
  水力段塞追踪器、**段塞捕集器容积设计**、立管与平台段路由。
- **沉积**：水合物动力学 + 可选**堵塞回写水力**（`blockage{}`）、蜡随液相输运并反馈有效直径
  （`d_eff = D√(1−w)`）、沥青质 onset、CaCO₃ 结垢、API RP 14E 冲蚀、携砂、清管（不回写持液场）。
- **工况**：泄压/放空/充压/置换日程、泵跳闸与电机惯量、站场动力学、环网与多分支网络逐边隐式、
  控制器族（管控制器类型 `pid · esd · psv · cascade · selector · scaler · switch · algebraic`，
  含抑制剂投加、变频泵频率、死区/限速语义，以及 OLGA 风格的
  `MODE / SETPOINT / SATURATED / RATELIMITED / ACTIVATED` 输出面）、泄漏检测与定位、
  关井—复启—凝液膜状态。
- **两流体管道阀门（§5.736）**：集中式局部损失 `K(t)·ρ·|q|q/(2A²)` 骑在 serial 与分支网络
  Newton 共用的混合动量行上，由共享日程求值器定价（`valveClose/valveOpen` 线性 ramp、
  多段 `valveSchedule` 事件表、与原始键逐字节等价的 `shutIn/startup` 别名、`valveJournal`
  相位事件行 + 每帧 `valveOut kv/valvdp`）；rate 边界、sealed 线与六方程路线响亮拒收阀门。
  层流锚逐帧闭式重放（`verify.twoFluidValve`，35 条）。
- **分布式环路承载两相物理（§5.737）**：`loopDyn` 一般环路分布式瞬态（面流量/cell 压力/
  节点压力的全隐式 Newton）新增声明式两相混合 opt-in：`loopDyn{ twoFluid{ rhoL; rhoG;
  muL; muG; alpha0; } }` 与 node `alpha`/pipe `alpha0` 持液率键（∈[0,1]，缺省继承）。
  Newton 方程组一行未改——每个 face 定价其上游 cell 冻结 alpha 的线性混合 `rho_m/mu_m`
  （分裂式），每步水力提交后逐 cell 持液率按新提交面流量做隐式迎风输运（边界流入取节点
  declared alpha）。twoFluid 算例每帧追加 17 位 `loopAlpha` 行、单相算例逐字节不变。
  checker 从 stdout 独立闭式重放整条 march（层流串联递推 + 迎风平移，单管与定压分割双管；
  `verify.transientLoopTwoPhase`，28 条）。
- **风险读数**：逐帧 `riskReport{}`（冲蚀速度比、水合物过冷度分级、CO₂/H₂S 酸性分级），只读、
  绝不改动解。

### 通用三维多相 CFD（对标 Fluent）

非结构多面体有限体积内核，C++20，默认零第三方依赖。

- **离散**：`fvMatrix` + Gauss linear / least-squares 梯度与限幅器；对流
  `upwind | linear | central`（`fvm::div` 白名单）+ TVD 限幅族；`QUICK / NVD(SMART) / WENO`
  目前只是 reconstruction / 可压 app 的延迟修正路径（不在默认 `fvm::div` 白名单）；  时间
  `Euler | backward | BDF2`（opt-in 统一 Crank–Nicolson theta 分裂由
  `schemes { ddt CrankNicolson; cnTheta; }` 驱动 `fvm::ddtScheme` /
  `fvMatrix::beginCnSplit`，覆盖湍流输运、VOF 代数 alpha、空化 alpha、Euler–Euler
  alpha/湍流输运与 SIMPLE 瞬态动量 `simple { dt; }`；能量方程走独立 `energy { cnTheta; }`
  分裂，PISO 动量臂保留独立 `piso { cnTheta; }`；VOF geometric PLIC 拒收 `cnTheta < 1` 的 CN；
  `ddtExceptions` 接受 `CrankNicolson`）；
  双时间步（RBNS）隐式 Euler；残差/线性迭代/CFL/ddt 诊断；误差量
  局部加密（相分数、涡量、标量、剪切、残差五类探针）。
- **相热双温度并入六排全耦合块（§5.734）**：`thermal { phaseThermal {...} }` 与
  `sixEquation { implicitPV true; fullyCoupled true; }` 组合时块 Newton 扩成六排未知
  `[uG, uL, alpha, gasMass, Tl, Tg]`（W=5 路径逐字节不变）：R4/R5 分相能量行带各自容量、
  持液率加权壁导 `a·kw / (1−a)·kw`、隐式相间交换与面焓 receive-capacity 输运（能量行不带
  潜热源——壁面相变经冻结线性化 `gam = g0 + g1·alpha` 骑 holdup/气相质量两行，tsat 从步首
  格心 EOS 压力冻结），压强律骑容量加权混合温度并拆 `dpdTl/dpdTg` 两列，`formation {}` 在
  块/分裂两路径组合且 ledger 精确闭合（`intake = storage + far + latent`、`qWall = −intake`）。
  块臂对 composition / blackOil / massTransfer / hydrate / wax / freezeout / momentum /
  volumeSource 响亮拒收。`verify.twoFluidPhaseCoupled`（64 条）从打印单元独立重放 Tm 恒等式、
  `qpc = L·gam·A`、冻结 gam、精确单步质量行映射、LF 持液率全量守恒、逐步相能量残差与 ledger。
- **AMG 容差复用（§5.738）**：`simple { linearSolver amg; amgReuseTol <tol>; }` / `piso` 同键——
  稀疏结构逐位相同且数值漂移 ≤ `tol` 相对（inf 范数）的压力方程复用唯一聚合层级，由 `refreshValues`
  从**当前**矩阵重推平滑对角、Galerkin 值与最粗层因子（绝不用陈旧算子）；台账行
  `amg: refreshes N tol T setupWall S solveWall C cgSolves K` 仅在声明 `tol` 时打印，缺省 0 保持
  §5.418 bit-exact 复用逐字节不变。自停放的 `wip-amg` 分支合并，`csrDiagSlot`/`csrFold` 快路径原语
  并入共享头 `AmgKernel.h`（散射累加顺序与新鲜 Galerkin 构建完全一致）。
- **工业规模多物理登记算例（§5.750）**：`tests/cases/industrialMultiphysicsDuct/case.dict` 在 1,000,000 单元
  （200×100×50）加热通道上运行 2 步 PISO，耦合 k-ε 湍流、浮力热能与壁面热流；`verify.industrialMultiphysics`
  52 条判据从 stdout 独立重推 k0/eps0、壁面律 y+、热通量守恒、能量平衡与浮力不对称性；实测耗时与场锚点登记于
  `tests/benchmarks/industrialMultiphysics.tsv`（93.76 s）。
- **B-rep STEP 装配变换（§5.749）**：`chflow-3d-brep-import` 按 AP214/AP210 解析产品结构链
  `NEXT_ASSEMBLY_USAGE_OCCURRENCE` → `PRODUCT_DEFINITION_SHAPE` → `SHAPE_DEFINITION_REPRESENTATION` →
  `ADVANCED_BREP_SHAPE_REPRESENTATION`，由 `REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION` 指向的
  `ITEM_DEFINED_TRANSFORMATION` 取出父/子 `AXIS2_PLACEMENT_3D` 参考架，沿层级合成逐实体刚体变换并作用于
  `CARTESIAN_POINT`/`DIRECTION`（支持多实例与嵌套子装配；无 NAUO 文件逐字节不变）；新增 additive 行
  `brepImport: assembly placedSolids N`（`verify.brepImport` 350 条：三实例与两级嵌套装配对独立 Python 镜像
  逐值一致 + `stl-repair` 闭合水密，新增 10 条拒收）。
- **B-rep 带裁剪环的 B 样条曲面面片（§5.748）**：`chflow-3d-brep-import` 支持带 `SURFACE_CURVE` + `PCURVE`
  参数环的 B 样条/有理 B 样条面片：轴对齐矩形外环与可选内矩形孔（边界对齐曲面节点断点），同曲面各面片共享
  全局自适应网格细分以保证拼接缝焊合；新增 additive 行 `brepImport: spline trimmedFaces N`（与 `splineSurfaces N`
  并行，`verify.brepImport` 328 条：2×2 面片剖分与带孔内环面片 + 4 个填孔面片对独立 Python 镜像逐值一致 +
  `stl-repair` 闭合水密，新增 9 条拒收）。
- **B-rep 球极闭合 B 样条 / 有理曲面（§5.747）**：`chflow-3d-brep-import` 支持 u 向周期、v 向两端
  夹紧且首尾控制列各自塌缩为单点的无界 B 样条与有理 B 样条曲面（球/椭球/穹顶拓扑），共用张量积
  de Boor 与 5 点平坦度自适应网格，极点单元出 1 三角、内部单元出 2 三角，沿用 16384 点上限与
  additive 行 `brepImport: spline splineSurfaces N`（`verify.brepImport` 303 条：精确有理单位球与非有理
  球极闭合面对独立 Python 齐次镜像逐值一致含容差焊接点数 + `stl-repair` 闭合水密，新增 8 条拒收）。
- **B-rep B 样条 / 有理回转母线（§5.746）**：`chflow-3d-brep-import` 支持 `SURFACE_OF_REVOLUTION` 的
  `swept_curve` 为轴向半平面内的非有理 `B_SPLINE_CURVE_WITH_KNOTS` 或有理 `RATIONAL_B_SPLINE_CURVE`
  complex entity 母线；母线半径须恒正、沿轴向单调，两端由两条同轴全圆 `CIRCLE` 边与两条与母线采样一致的
  B 样条 seam 边封闭，且母线半径不得超出端圆半径。沿用 additive 行 `brepImport: swept ... revolvedFaces N`
  与 `brepImport: spline splineEdges N`（`verify.brepImport` 279 条：二次非有理与加权有理母线对独立 Python
  镜像逐值一致 + `stl-repair` 闭合水密，新增 5 条拒收：离轴平面、塌半径、半径超端圆、轴向非单调、seam 漂移）。
- **B-rep 有理（NURBS）曲面（§5.745）**：`chflow-3d-brep-import` 支持无界闭合有理张量积曲面的 STEP
  complex entity 实例 `( BOUNDED_SURFACE() B_SPLINE_SURFACE(...) B_SPLINE_SURFACE_WITH_KNOTS(...)
  GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_SURFACE(((...))) REPRESENTATION_ITEM('') SURFACE() )`，
  以齐次坐标张量积 de Boor 求值（权重网格须与控制网同形、有限且 > 0；接缝控制行/列与权重均须重合）；
  沿用 §5.744 的 additive 行 `brepImport: spline splineSurfaces N` 与 16384 点上限；带边界/裁剪面片与
  球极闭合仍响亮拒收（`verify.brepImport` 258 条：精确有理环面与非方 7×9 加权控制网对独立 Python
  镜像逐值一致 + `stl-repair` 闭合水密，新增 4 条拒收）。
- **B-rep 闭合 B 样条曲面（§5.744）**：`chflow-3d-brep-import` 支持无界 `ADVANCED_FACE` 上的简单实体
  `B_SPLINE_SURFACE_WITH_KNOTS`（双向闭合且接缝控制行/列重合，环面拓扑）：张量积 de Boor 求值，
  按节点区间均匀网格并以 5 点单元平坦度 ≤ tol/2 自适应加倍（16384 点硬上限响亮拒收），双向环向闭合、
  按正有符号体积定外向。新增 additive 行 `brepImport: spline splineSurfaces N`；带边界/裁剪面片、
  球极闭合与有理曲面仍响亮拒收（`verify.brepImport` 238 条：9×9 二次管面与 7×9 非方控制网对独立
  Python 镜像逐值一致 + `stl-repair` 闭合水密，新增 8 条拒收）。
- **B-rep 有理 B 样条（NURBS）曲线（§5.743）**：`chflow-3d-brep-import` 支持 STEP complex entity
  实例 `( BOUNDED_CURVE() B_SPLINE_CURVE(...) B_SPLINE_CURVE_WITH_KNOTS(...) CURVE()
  GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_CURVE((w...)) REPRESENTATION_ITEM('') )`，合成带权重的
  `RATIONAL_B_SPLINE_CURVE` 并以齐次坐标 de Boor 求值（权重须有限且 > 0、个数等于控制点数）；有理曲线共用
  `PLANE` 环边与 `SURFACE_OF_LINEAR_EXTRUSION` 剖面两条路径（平移复制边界的权重须与剖面一致，1e-12 相对容差），
  其余 complex entity 实例仍响亮拒收。`verify.brepImport` 214 条：精确单位圆 NURBS 与有理二次拱形剖面对
  独立 Python 齐次采样器逐值一致 + `stl-repair` 闭合水密，新增 4 条拒收（权重个数、零权重、边界权重不一致、
  残缺 complex 实例）。
- **B-rep 非有理 B 样条边与剖面（§5.742）**：`chflow-3d-brep-import` 支持简化实体
  `B_SPLINE_CURVE_WITH_KNOTS`（可选前导 name、degree、控制点、节点重数、节点表、knot_spec；
  de Boor 求值 + 弦高 ≤ tol/2 自适应细分，深度上限 24、4096 点上限响亮拒收），既作为 `PLANE`
  环上的一般曲线边，也作为 `SURFACE_OF_LINEAR_EXTRUSION` 剖面（剖面须垂直于挤压方向，两条平移
  复制 B 样条边界的 degree/节点/控制点平移量须一致，seam LINE 端点须落在剖面端点）。additive 行
  `brepImport: spline splineEdges N` 仅在读到 B 样条边时打印；有理 B 样条、`B_SPLINE_CURVE` 与
  B 样条曲面仍响亮拒收（`verify.brepImport` 194 条：二次拱形、含内部节点三次、闭合二次透镜三族
  剖面对独立 Python 镜像采样器 + `stl-repair` 闭合水密，新增 5 条拒收）。
- **B-rep 偏置曲面（§5.741）**：`chflow-3d-brep-import` 把 `OFFSET_SURFACE` 按五种解析基面解析为
  等价解析面（PLANE 沿法向平移 `d`、CYLINDRICAL/SPHERICAL 半径 `+ d`、CONICAL 基圆半径
  `+ d/cos(半锥角)`、TOROIDAL minor 半径 `+ d`），复用既有分支的边界/角区间/半径/同心校验三角化；
  非解析基面（swept/B-spline）、嵌套偏置、非数值/非有限 distance、把基面半径压到 ≤0 的偏移均
  响亮拒收。additive 行 `brepImport: offset offsetFaces N` 仅在出现偏置面时打印；
  `verify.brepImport` 165 条（偏置圆柱/锥台/平面/球/环面与各自普通体一致 + stl-repair 闭合水密，
  新增 4 条拒收）。
- **B-rep 步进曲面族（§5.740）**：`chflow-3d-brep-import` 开始接受此前直接拒收的两类步进解析曲面——
  `SURFACE_OF_LINEAR_EXTRUSION`（`CIRCLE` 剖面沿自身轴线拉伸）与 `SURFACE_OF_REVOLUTION`（轴向半平面内
  `LINE` 母线绕 `AXIS1_PLACEMENT` 轴旋转，半径沿母线线性插值以支持锥台类）。逐项校验剖面/母线类型、
  圆边界同心与半径匹配、同角区间、seam 平行（旋转面另查中点落面）、轴向跨度与半径不塌缩，非法几何
  响亮拒收。新增 additive 行 `brepImport: swept extrudedFaces N revolvedFaces M`（仅出现步进面时打印）；
  `verify.brepImport` 126 条（拉伸柱体与旋转锥台对独立闭式体积/面积 + `stl-repair` 闭合水密）。
- **Fluent `.cas` → polyMesh 构建（§5.739）**：`chflow-3d-fluent-cas` 把保留的连接性升格为求解器级
  `polyMesh`（`FluentCasMesh::toPolyMesh`）：internal faces 保持文件顺序在前、boundary faces 按 zone
  分组随后；interior face 写成 c0 > c1 的交换 cell 并反转顶点环（owner→neighbour 法向由环携带）；
  patch per boundary zone（名从 `(45)` 回填或 `zone_<id>`，type 用 `patches{}` 覆盖优先，否则 bc 映射
  4/10/20/9→inlet、5/36→outlet、7→symmetry、其余→wall），cellZones 变 cell regions。
  `mesh { format fluent-cas; }` 与 gmsh 并列成为求解器侧网格格式。periodic-shadow 对与
  interface/porous-jump/parent bc 响亮拒收（AMI 语义与周期平移向量未定价），无 owner/neighbour 契约
  的 face 同样拒收。§5.735 报告行逐行不变——polyMesh 块是 additive（`verify.fluentCasMesh`，18 条）。
- **Fluent legacy ASCII `.cas` 网格读取骨架（§5.735）**：`chflow-3d-fluent-cas` 解析 Fluent 传统
  ASCII 算例文件（格式三方核实：ANSYS Appendix B legacy 格式、TGrid Appendix B、STAR-CCM+ 导入器）：
  引号感知括号树扫描、段内索引十六进制（仅 `ND` 维度是十进制）、三大计数声明、逐 zone 区间无缝
  覆盖、face body 宽度（tri/quad/mixed 逐面前缀）、bc-type 白名单，`(45)` zone 名在 cell/face
  两个独立 id 空间下双键回填；二进制段、2D 网格、越界连接与顶层垃圾响亮拒收，未知段 skip+record
  （向前兼容）。报告节点/单元/面计数、bbox、逐 zone first/last/bc/面类型/名字与周期对。边界：
  连接性校验后即弃——polyMesh 构建与求解器侧网格转换未做。
- **两流体结构化结果文档（§5.733）**：`chflow-1d-twofluid` 的 `output { json <path>; }` 由内核写出
  `kind: chuanflow-twofluid-result` v1——从与逐帧打印同一批 readout 访问器记录：`meta`（kernel、SI、
  mode network|serial、pipes、sections、junctions、dt、endTime、reportEvery、adaptive）、`status`（frames、
  steps、finalTime、completed）与长表 `series`（首列 `t` 帧时钟，沿用 5.730 的 `chuanflow-results-table`
  信封）。常驻表：`frames` 与网络核心 `junction`/`pipe`/`pnode`/`pcell`，或串行核心 `node` 与 69 列
  `cell`（67 个门控列：slip、zone、pA/pT/rhoA/aA、水合/蜡/冻结/堵塞/塞子、沥青质/结垢、夹带/抑制剂/
  平衡、乳液流变、砂/床、壁温、六方程速度、沉积层、水相/水动量/三相位持液率与相热列；未打印的门控列为
  null）。单元伴随表 `cellComposition`/`pcellComposition`（comp、三相位 bO..bcl、z*、eos rG/rL/y*、
  gasComposition gY*）、`cellBlackOil`/`pcellBlackOil`、`cellTabPvt`；可选流动保障族（`staticHold`、
  `waterMom`、`gasLift`、`plug`、`zoneTracking`、`zoneTrackingZone`、`threePhase`、`plugTravel`、
  `plugLump`、`stratified`、`htcMap`、`satFlash`、`fcp`、`aunode`、`face`、`fcpface`、`face3`、
  `sandclamp`、`titration`、`slugstat`、`sandprod`、`sandprodP`、`riskErosion`、`riskHydrate`、
  `riskCorrosion`、`slugCount`、`slugbody`、`slugtrackCount`、`slugtrack`、`slugStats`、`slugcap`、
  `slugcapStats`、`purge`、`pig`、`terrainCount`、`terrainDip`、`terrainDeposits`、`terrainSlug`、
  `thermal`、`phaseThermal`、`formation`、`formationE1`、`form`）；事件日志（`slugtrackEvent`、
  `slugcapEvent`、`purgeEvent`、`pigArrivals`）仅在日志有记录时组成 `events` 对象。只写文件：stdout 与
  无块运行逐字节相同；未知键、打不开路径均响亮拒收。`verify.twoFluidResultJson`（1664 条）在 47 臂
  （网络/串行核心、组分/黑油/真实 EOS/气相组分、三相位、全耦合、声学、风险、分区 PVT、水动量、自适应、
  塞子传播、段塞跟踪/捕获、purge、清管、地形、地层与沉积/流变/砂族）上逐行逐值对打印行，并钉住门控与
  确定性契约。
- **瞬态结构化结果文档（§5.732）**：`chflow-1d-transient` 的 `output { json <path>; }` 由内核写出
  `kind: chuanflow-transient-result` v1——从与逐帧打印同一批 readout 结构体记录：`meta`（kernel、SI、
  节点/管数、dt、endTime、startTime、reportEvery、adaptive、energy）、`status`（frames、steps、finalTime、
  completed）与长表 `series`（首列 `t` 帧时钟、一行一条实体记录，沿用 5.730 的
  `chuanflow-results-table` 信封）：常驻五表 `nodes`（p/alpha/hydrate/T，无 `energy{}` 时 T 为 null）、
  `pipes`（q 及可选 dpConv/staticHold/sssvK/sssvSealed/chokeK/espSpeed/espHead，缺失为 null）、
  `volumes`、`branches`、`global`；仅当算例声明时出现的 `reservoir`、`reservoirDep`、`station`、
  `stationMach`、`annulus`、`bop`、`pig`、`pigOut`、`tracerAge`、`tracerOut`、`ctrl`、`ctrlOut`、
  `valveOut`、`leakOut`、`pumpOut`、`wellOut`、`nodeOut`、`sourceOut`、`netControl`；以及仅当日志有记录时
  出现的 `events`（`pigArrivals`、`shutIn`）。只写文件：stdout 与无块运行逐字节相同；未知键、打不开路径、
  `loopDyn{}` 声明 json 均响亮拒收。`verify.transientResultJson`（534 条）在 13 臂（核心、自适应、能量/
  示踪/泄漏与十个设备族）上逐行逐值对打印行，并钉住门控与确定性契约。
- **耦合多物理断点续算（§5.731）**：1D↔3D 瞬态耦合块 checkpoint 不再拒收湍流 / 能量 / 相 / 可压四类物理——
  `DetailBlock::saveState` 写物理声明 meta（`Turbulence`、`Energy`、`Phases`、`Compressible`）、湍流场
  `k` / `diss` / `nut` 与模型创建时的两个 inlet Dirichlet 值、能量温度 `T` 与输运液相份额 `alpha`；
  `restoreState` 先精确比对 meta 再恢复各场（湍流等到首个 `lossAt()` 懒建 `RansModel` 后经
  `restoreTransportedFields` + `restoreInletValues` 装填；能量恢复后调 `refreshAfterRestore()` 重建浮力/液体
  分数；相走 `PhaseField::restoreAlpha`）。仅带辅助输运/应力场的湍流模型（transition、RSM、DES/IDDES、SAS、
  v2f、dynamic Smagorinsky/WMLES）仍响亮拒收；可压 duct 为无状态代数推进，只由 meta 守卫。
  `verify.coupledCheckpointPhysics`（88 条）在四臂（k-Omega SST、稳态热耦合、输运 alpha、可压）上要求
  whole / save / restart 的 VTU 场与步骤日志逐字节相同，验证毒化 `k` / `alpha` 会改变续算轨迹，并断言截断
  `T`、meta 失配与 `v2f` checkpoint 响亮拒收。
- **统一结构化结果数据（§5.730）**：`chflow-1d-steady` 的 `output { json <path>; }` 直接由内核写出
  统一 JSON 文档（`kind: chuanflow-steady-result` v1），从与 stdout 文本行同一批结果结构体组装：
  `meta`（kernel、SI、5.729 模式与流体类、计数）、`status`（converged、iterations、residual、
  relativeResidual、newtonSolver、jacobianNnz）、`tables.nodes` / `tables.pipes`（统一表信封
  `chuanflow-results-table`，columns 带 key/label/SI 单位，rows），以及只在对应结果存在时出现的
  可选节：`thermal`（5.400）、`tracers`（5.424，边界节点 null）、`composition`（5.507，每组分
  `mole:<component>` 列）、`conservation`（5.728 报告）、`compatibility`（5.729 报告）。非有限数→
  JSON null，数字 17 位有效数字，不含时间戳（两次运行逐字节一致）。只写文件：stdout 与无块运行
  逐字节相同；打不开路径响亮拒收。新增 `verify.steadyResultJson`（84 条）严格解析（拒 NaN token）
  并把信封、表与每个可选节逐值与文本行对齐，同时钉住门控与确定性契约。
- **模型兼容矩阵（§5.729）**：稳态网络的「求解模式 × 模型特征」裁定收敛为单一真源数据表
  `cf/1d/ModelCompatibility.h`：4 个模式（`steady`、`thermal-picard`、`thermal-implicit`、
  `thermal-monolithic`）× 10 个特征（`constant-fluid`、`pvt-table`、`live-flash`、`black-oil`、
  `tracer`、`stream-tracking`、`composition-tracking`、`separator-row`、`leak-orifice`、
  `flow-assurance`），每格 Supported / Refused + 规范归因子串。可用 `chflow-1d-steady
  --compat-matrix` 无算例查询（`compat matrix modes 4 features 10 cells 40` +
  `compat cell <mode> <feature> supported|refused "<reason>"`）；或逐算例 opt-in
  `compatibilityReport { enable true; }`，求解前打印 `compatibility matrix mode <mode>
  features 10` 与每特征 `compatibility feature <name> declared yes|no cell
  supported|refused "<reason>"`（缺省 / `enable false` 无输出且其余逐字节不变；未知键与非布尔
  `enable` loud 拒收）。`steady` 十项全支持；三个 thermal 模式在这十项上同判（`constant-fluid`、
  `stream-tracking`、`composition-tracking`、`leak-orifice`、`flow-assurance` 拒，其余支持）；
  黑油/PVT 网络上的 `leak{}` 由静默忽略改为响亮拒收。新增 `verify.modelCompatibility`（133 条）：
  矩阵数据自检、40 格逐格探针（Supported 收敛 / Refused 带自身归因）、每探针附
  `compatibilityReport` 核对 declared 集合与 cell、门控逐字节。
- **统一稳态守恒报告（§5.728）**：顶层 opt-in `conservationReport { enable true; }` 为收敛后的
  稳态网络打印一本统一收支台账：头行（`nodes / pipes / boundaryNodes / species / energy`）+ 同形行
  `inflow / source / outflow / residual / relative`（`residual = inflow + source - outflow`，
  `relative = |residual| / max(inflow + outflow + |source|, tiny)`）。控制体：定压节点为边界，自由节点
  与声明的注入（`nodeExternalRate`、`pressureSources`、`sources{}`）为内部。质量取各管自己定律的通量
  （黑油 `fr.massRate`、PVT 进口密度×`|q|`、单相 `rho*q`）；示踪剂每 slot 一行 `tracer:<name>`，组分每
  组分一行 `component:<name>`（摩尔通量×摩尔分数，节点注入/抽采经 `buildCompositionZoneFluid` 折算）；
  能量行仅在热耦合开启时给出，由耦合报告的 `pipeMassRate / pipeHeatCapacity / pipeInlet / pipeOutlet`
  重推。块缺席或 `enable false` 不打印任何行、其余输出逐字节不变。响亮拒收：定压节点带外部源或
  PGL 表、分离器行、泄漏孔、非布尔 `enable`、未知键。`verify.steadyConservationReport`（98 条 + 5
  拒收）：从打印流量独立重推质量/示踪剂行、开关逐字节、边界供给孪生、黑油热耦合（质量 2.08e-16；
  混合 cp 能量残差 −9796.9887 W、relative 0.0051286910454173395，严格等于 `T_MIX*(W_in−W_out)`，
  均匀 cp 孪生闭合到 1.82e-16）、组分三行同口径相对残差 0.0050640265。
- **黑油 / 闪蒸 / 分离器热水力联立（§5.727）**：稳态单体 (p, T) Newton 的认证解析域
  （单相表、无 live flash / 分离器 / EOS-JT）逐位不变（仍 15 次单遍评估、(p+T)^2 审计、无新台账行）；
  其余域（黑油网络、live-flash 流体、分离器行、EOS 焦耳-汤姆逊行）改走**实测交叉块**：`J_pp`
  仍逐字取共享单遍水力定律，`J_pt/J_tp/J_tt` 由同一组合残差 `eval(p,T)` 中心差分逐列实测，报告
  新增 `monolithicJacobian measured` 行；`J_pt` 非零（黑油 `temperatureFeedback`、live flash）
  不再拒收而是入矩阵。三条耦合路径共享 `separatorEnthalpySplit`：进料焓在 stage 温度处按闪蒸
  液/气质量分劈给 `to` 与 `sepGasNode` 两个派生出口（stage 取声明的 `separator.temperature`，
  未声明取到达进料节点温度，闪蒸 stage 温度同步改读该节点温度，节点 T → 闪蒸 → 分劈 → 出口混合
  → 节点 T 闭成一圈）。新增 `verify.thermalCoupledDomain`（32 条 + 3 拒收）钉住解析台账不变、
  新类别与 Picard 同场（ΔT ≤ 1.2e-7 K）、dpMoved/`ptProbe` 与独立重推的出口混合温度；
  `verify.thermalMonolithic`、`verify.steadyThermalCoupled` 同步更新。
- **GUI 与内核统一模型 Schema（§5.726）**：`gui/frontend/dist/modelSchema.js` 用一张表声明每个
  编辑模型字段的内核字典目的地（管平铺键 / 嵌套块+键 / 名值 `tracerInjection`），
  `verify.guiModelSchema` 逐项对照 `network.cpp` / `transient.cpp` / `pointElementsApp.cpp` 与
  真序列化器输出（点元字段只进各自顶层块、不再漏进 `pipes{}`；回填按同一 schema 驱动）。
- **独立实验验证数据库与 GUI 健壮性（§5.722–§5.725）**：`tests/external/manifest.tsv` 以 10 列
  制表符（id/kind/path/rows/columns/delim/checker/sha256/source/license）逐条登记公开实验/现场
  真值数据集，`verify.externalDatabase` 守住清单语法、数据集 sha256/行数/列名完整性、带获取途径
  （URL/DOI/hdl/CORE/SOAR）的溯源注释块与 ctest 注册，并逐条拒收 11 类变异清单（未知 kind、重复
  id、缺文件、sha256 篡改、行/列不符、未注册 checker、空 source、字段数、缺溯源、占位词）；GUI
  三维切片等值线在空白域止步（`rasterizeSliceField` 覆盖门控，§5.724）；参数扫描在启动任何引擎
  进程之前拒收空 token、非数值 token 与越域取值（§5.725）。
- **冻结流场伴随与 UQ（§5.720）**：`chflow-simple-foam` opt-in `objective { cells; component; }`
  + `adjoint { }` 转置**收敛后**的 SIMPLE 动量行（`div(phi,U) − lap(ν,U) = −V grad(p)`，不动点处
  精确成立；solveUError 台账 1.2e-5），`dJ/dν = λᵀ(b_lap − A_lap·U)` 对冻结系统自身中心差分锚定
  到相对 8.3e-7；`uq { samples; relativeStddev | stddev; seed; reportSamples; }` 逐样本扰动 ν
  重解冻结系统（同 seed 逐位复现，type-7 分位，stddev 落在 |dJ/dν|·σ_ν 的 MC 带内）。
  湍流 / 能量 / 物性 / 多孔 / 旋转系 / 体力 / 瞬态 dt 臂响亮拒收；全 SIMPLE 重收敛导数塌缩
  （固定流量槽道），作为**另一个量**如实报告、不冒充一致。
- **压速耦合**：SIMPLE、瞬态 PISO（动网格满足 GCL）、密度基显式可压 + **HLLC**、低马赫变密度
  PISO（变密度路径仍是不可压投影，不是低马赫可压压力方程）、几何多重网格、
  Krylov / Eigen / PETSc 后端、checkpoint / restart（1D 瞬态、3D Euler–Euler、PISO、VOF surfaceTension 动量分支、可压推进（§5.717，分裂重跑逐位相同）与 1D↔3D 瞬态耦合接口（§5.717，含接口残差历史与 3D block 暖启动场；湍流/能量/相场/可压 block 与 accelerate 割线历史响亮拒收）；
  SIMPLE（仅 §5.714 单步瞬态臂）/ 燃烧 / CHT / DPM / 辐射为稳态收敛解、无时间轨迹，checkpoint 不适用）；1D 稳态 Newton 可选稀疏行存储求解
  `solve { sparseNewton true; }`（`SparseSolve.h`，默认稠密逐字节不变）。
- **湍流全族**：层流；k-ε 标准/realizable/RNG；k-ω SST/BSL；SA；γ–Reθ 转捩；
  **DES / DDES / IDDES**；**LES**（Smagorinsky、WALE、动态、壁模型 WMLES）；完整二阶矩
  **LRR-IP / SSG**；SAS；v²-f；y⁺/y* 报表 + 标准/增强/可缩放壁面函数。
- **多相**：**VOF + PLIC** 重构、界面锐化、接触角、薄液膜与液滴撞击；相变（蒸发/冷凝、熔化、
  Marangoni）；**Euler–Euler** 双流体 + 双峰粒径群、阻力/升力/虚质量/历史力、湍流扩散、界面压缩；
  **DPM** 单向与动量双向 + TAB 破碎、聚并、软球 DEM；QMOM / PBM 群平衡；可压 VOF 声速闭合；
  VOF surfaceTension 动量分支经与 pisoFoam 同一 PisoSolver 接入 makeTurbulence 湍流全族（§5.721，均匀 alpha 档与 piso 逐位孪生）；
  Zwart–Gerber–Bernard 输运型空化。
- **热/燃烧/辐射**：共轭传热 CHT、壳导热、组分与焓输运、单步/详细化学/**EDC**/**flamelet**
  燃烧（含着火熄火极限；污染物目前为点元后处理）、P1 / 离散坐标 DO / 面辐射 SEPGRADE、
  多孔介质 Darcy–Forchheimer、自然对流与 Boussinesq 浮力。
- **动网格族**：ALE + GCL、**滑移网格**、**overset 重叠网格**、6DOF 刚体（含静水恢复力）、
  小变形 **FSI** + 结构动力学、动网格 + VOF、保形多面体 AMR + 负载迁移、旋转机械 MRF。
- **声学**：PISO 内探针/观察点时程采样、FW-H 面元、紧致四极子、宽带频谱。
- **并行**：自研递归坐标二分（RCB）域分解 + 显式逐域份数、分布式线性求解与归约、
  MPI 输运 halo（α/T/k/ε）、MPI 滑移网格、MPI 非共形界面（2 rank）、MPI 单相 SIMPLE/PISO、
  分布式 AMR 标记 + 按工作量加权负载迁移 + 分区聚合（`chflow-3d-mpi-amr`，细化算子本身仍在 rank 0 执行）；
  **未使用** scotch / metis 等第三方图分区器。
- **I/O**：VTU/VTK（ascii/binary、PVD 序列）、EnSight、CGNS、Plot3D、Gmsh `.msh`（ASCII）与
  OpenFOAM ASCII `polyMesh` **导入**、Fluent legacy ASCII 网格**导出**、CSV/JSON/MessagePack、
  可选 HDF5。

### 1D ↔ 3D 联合仿真（特色）

管网的一条或几条边可被**替换**为三维详细区，界面协商 `压降 ↔ 速率`（并可带热量与分布式入口
剖面）直到两侧一致。

- 稳态**与**瞬态、单边**与**多边同时，界面 Aitken / IQN-R 准 Newton 加速。
- 逐边声明：区域惯量归属 `inertiaFrom`、对流项归属 `convectiveToRow`、时间格式
  `ddtFrom`、入口形状 `flat | parabolic | power1/7`，且动量通量因子 β 由块**自己的**边界面读回。
- 求解器依赖图 + 成环检测 + 拓扑排序执行；能量/质量/动量/熵账本打印并被断言；
  守恒型非匹配界面映射（`ConservativeSurfaceMap`）支撑 3D ↔ 3D 块间接口；SystemC 风格组件联合仿真。
- 伙伴块已支持层流/RANS、冻结两相场、等温可压管道、provider 物性。
- 输运 α 把循环**双向闭上**（§5.719）：块可声明 Wallis 漂移通量滑移（`phases { slipVelocity u; }`
  ——`j_l = α·u + u_s·α(1−α)`，稳态持液率是 `α·u + u_s·α(1−α) = α_in·u` 的根，越过 0.9×plug
  速度响亮拒收，内层按离散平衡残差接受）；`couple { feedback { alpha yes; } }` 把块持液率
  回灌 1D 行重力头（`ρ_mix·g·elevation`），所有权劈开——行拥有持液率头、伙伴拥有其余
  （gravity 伙伴与瞬态界面响亮拒收）。

### 统一 PVT 物性库

`src/pvt`（96 文件）为单一真相源：PR（含体积平移）、SRK、PSRK、CPA、GERG-2008、IAPWS-95、
LLE/VLLE、UNIFAC、黑油相关式（Standing、Vazquez–Beggs、Marhoun、DAK、Beal、Petrosky–Ford、
Fetkovich、示踪气）、live/dead 油与水、盐水与 CO₂/H₂S 腐蚀化学、水合物与蜡相平衡、
Lohrenz–Bray–Clark 组分黏度、Weinaug–Katz 表面张力、TP/PH/TV/T-S 闪蒸、分离器级联、
酸气腐蚀速率模型（Norske Skog、Nyborg–Smith、de Waard）。

---

## 架构与依赖纪律

```
src/common/     cf_common   字典解析、日志、稀疏 CG/BiCGStab、单位、表格 IO
src/pvt/        cf_pvt      EOS、闪蒸、黑油、盐水、腐蚀、水合物/蜡
src/1d/         cf1d        稳态管网、瞬态两流体、节点分析、点元、优化
src/3d/         cf3d        polyMesh、fvMatrix、SIMPLE/PISO/可压、湍流、VOF/EE/DPM、MPI
src/coupling/   cf_coupling 1D↔3D 与 3D↔3D 界面协商、守恒映射
src/bindings/   chflow_core pybind11 绑定
cli/            Rust 分发器（不含任何物理）
gui/            Tauri 2（Rust 宿主 + 零 npm 的 ES module 前端）
python/         chflow 包 + 伴随/历史拟合工具
tests/          561 份 case 字典、verify.* checker、单元测试、基准台账
```

**由构建与测试共同守护的依赖规则（实测，非愿景）**

- `cf3d` / `cf_common` 内 **0** 处 MPI 调用；只有 app 层 `*-mpi-*` 可执行文件用 MPI。
- `cf3d` **不**依赖 `cf_pvt`（架构门 F）：物性适配器住在 app 层头文件里。这既是纪律，也是 3D
  真实气体路径窄于 1D 的直接原因（见[已知差距](#已知差距)）。
- 1D 侧唯一合法链是 `cf1d → cf_pvt → cf_common`。
- GUI 前端不 import 任何内核目录，只拉起可执行文件。

`dd45808` 规模：**≈15.5 万行 C++**（cf1d 6.6 万 / cf3d 6.1 万 / cf_pvt 1.4 万 / coupling 0.63 万 /
bindings 0.48 万 / common 0.34 万）、**Rust 3.9 k 行**（CLI 426 行 + GUI 宿主 3.5 k 行）、
前端 **3.83 万行** JS/HTML/CSS、
**103** 个求解器/工具可执行文件、**563** 份 case 字典、**530** 个 `tests/check_*.py`、**644** 项在册回归（MPI 可用配置）。

---

## 构建

依赖：CMake ≥ 3.24、C++20 编译器。开发主力在 macOS（AppleClang），Linux（GCC）与 Windows
（MSVC）同样可构建；GitHub Actions 现有 `linux-gcc`、`windows-msvc`、`linux-no-mpi`
（硬禁 MPI 的全量回归）、`macos-clang`（AppleClang 全量回归）、`kokkos-serial`、
`kokkos-cuda-compile` 六个作业（5.660 起）。
可选：MPI、Python 3 + pybind11、Rust（CLI 与 GUI）、Node（GUI 测试）、PETSc、Eigen、Kokkos、OpenMP。

```bash
git clone https://github.com/zhaohai666/ChuanFlow.git
cd ChuanFlow
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
ctest --test-dir build -j6        # 620 项，8 核笔电约 20 分钟
```

| 选项 | 缺省 | 说明 |
| --- | --- | --- |
| `CHFLOW_WITH_PYTHON` | `ON` | 经 `FetchContent` 拉取 pybind11（v2.13.6）；需要 Python 3 开发头，缺失时只打印一行 STATUS 并**静默跳过**绑定与 `python.*` 测试 |
| `CHFLOW_WITH_EIGEN` | `OFF` | Eigen ILU-BiCGSTAB 后端（`third_party/eigen`） |
| `CHFLOW_WITH_PETSC` | `OFF` | PETSc GMRES+ILU 后端 |
| `CHFLOW_WITH_OPENMP` | `OFF` | OpenMP 并行后端 |
| `CHFLOW_WITH_KOKKOS` | `OFF` | Kokkos（见 `scripts/gpu/README.md`） |
| `CHFLOW_SANITIZE` | `OFF` | CI 用的 ASan+UBSan 构建 |
| `CHFLOW_GUI_NODE` | 自动 | 前端/DOM 测试使用的 Node |
| `BUILD_TESTING` | `ON` | 标准 CTest 选项；`OFF` 完全跳过 tests 子目录（5.660 起生效） |

> **MPI 在构建期是可选的**（5.660 修复）：默认构建在**没有任何 MPI 工具链**的机器上也能
> configure / build / 全量回归通过。MPI 门控的套件只在找到编译器与启动器时注册；
> `verify.p1StructurePolyAmr` 的串行腿两种情况下都在册。`-DBUILD_TESTING=OFF` 现在真正跳过
> tests 子目录（标准 `include(CTest)`）。要启用分布式套件，显式给出 MPI 位置：
> ```bash
> cmake -S . -B build -DCMAKE_PREFIX_PATH=/path/to/openmpi
> ```
> 运行期 MPI 仍是 opt-in：不声明就没有任何串行结果变化。

---

## 快速上手

以下四条命令均在 `dd45808` 的全新构建上**实跑通过**，输出为真实结果。

```bash
# 1 · 稳态管网 + 偏心环空（5 节点 / 12 管）
./build/src/1d/apps/chflow-1d-steady tests/cases/steadyAnnulus/case.dict
# [chflow] network: 5 nodes, 12 pipes
# [chflow] pipe AnnLam Q 0.000262512537755 v 0.167120672029 Re 56.82102849001636 f 1.68492556143 dp 10000

# 2 · 多组分 TP 闪蒸（水 + 甲烷 + 丙烷 + 正己烷，PR + LBC）
./build/src/pvt/apps/chflow-pvt tests/cases/pvtThreePhase/case.dict
# [chflow] pvt flash T 300 p 200000 beta 0.839470613965 single 0 iterations 18 converged 1 residual 8.68e-13

# 3 · 三维瞬态 PISO 过多孔床（80 单元）
./build/src/3d/apps/chflow-piso-foam tests/cases/fvm3dPisoPorous/case.dict
# [chflow] mesh: 80 cells, 401 faces (79 internal, 0 periodic), 6 patches, volume 0.01
# [chflow] t 2 uMax 0.120787539909 cont 2.79421646411e-10 correctors 1

# 4 · 管网两条边换成三维详细块
./build/src/coupling/apps/chflow-coupled-1d3d tests/cases/coupled1d3dMulti/case.dict
# [chflow] network+block: X1 block has 1000 cells and 6 patches; nu 0.000125; turbulence laminar
```

| 想做的事 | 入口 |
| --- | --- |
| 稳态管网、节点分析 / IPR–VLP、流动保障、结垢、优化 | `chflow-1d-steady`、`chflow-1d-nodal` |
| 瞬态分布式两流体（水合物、蜡、清管、地形） | `chflow-1d-twofluid` |
| 瞬态集总网络、控制器、站场 | `chflow-1d-transient` |
| 点元：嘴流、分离器、除沫器、段塞捕集器 | `chflow-1d-point-elements`、`chflow-separator` |
| 自动历史拟合 | `chflow-1d-historymatch` |
| 状态方程 / 闪蒸 / PVT 表 | `chflow-pvt` |
| 三维稳态 / 瞬态 / 界面追踪 | `chflow-simple-foam`、`chflow-piso-foam`、`chflow-vof` |
| 三维湍流 / 多相 / 分散相种群 | `chflow-3d-les`、`chflow-3d-wmles`、`chflow-3d-rsm`、`chflow-3d-ssg-rsm`、`chflow-3d-euler-euler`、`chflow-3d-dpm`、`chflow-3d-qmom`、`chflow-3d-mixture-pbm` |
| 1D↔3D 稳态 / 瞬态 / 多边 | `chflow-coupled-1d3d`、`chflow-coupled-1d3d-transient-multi` |
| MPI 并行 | `chflow-3d-mpi-flow`、`chflow-3d-mpi-piso`、`chflow-3d-mpi-physics`、`chflow-3d-parallel` |
| 网格 / IO 工具 | `chflow-openfoam-mesh`、`chflow-3d-poly-mesh`、`chflow-3d-mesh-quality`、`chflow-3d-stl-repair`、`chflow-reconstruction` |

**不存在** `chflow-benchmark-wasp`、`chflow-1d-optimize`、`chflow-1d-corrosion`、`chflow-1d-flowloop`
这些独立可执行文件：WASP 现场基准由 `chflow-1d-twofluid` 加 checker 脚本驱动，而管网优化、腐蚀/冲蚀、
IPR/VLP 环路是 `chflow-1d-steady` / `chflow-1d-nodal` 字典里的声明。可复现入口是 `ctest -R benchmark`。

---

## case 字典格式

声明式文本：`key value;`、`block { … }`、`#` 或 `//` 注释、**只收 SI 单位**（换算只在 GUI 显示层）。
未知键一律 fatal——拼错一个键不可能悄悄变成一个错答案。

```text
fluid {
  blackOil {
    density        850;
    bubblePressure 5000000;
    volumeFactors ( table (5000000 1.12) (10000000 1.08) );
  }
}

network {
  nodes { n1 0 0 0;  n2 1000 0 -50; }        # 名称 x y z（海拔 m）
  pipes {
    p1 { from n1; to n2; diameter 0.1; length 1000; roughness 1e-5;
         correlation   beggsBrill; flowPatternMap taitelDukler; }
  }
  sources  { n1 0.05; }                      # m3/s
  boundary { n2 pressure 3000000; }
}
```

`tests/cases/<name>/case.dict` 共 561 份现成算例，按消费它们的测试名索引
（`steady*`、`transient*`、`twoFluid*`、`hydrate*`、`slug*`、`fvm3d*`、`mpi*`、`coupled*`、
`optimize*`、`acoustics*` …）。

---

## 四种入口

**CLI（Rust）**

```bash
cargo build --release --manifest-path cli/Cargo.toml
CHUANFLOW_BIN_DIR=build/src/1d/apps \
  cli/target/release/chuanflow run steady tests/cases/steadyAnnulus/case.dict
```

可执行文件名为 `chuanflow`，只有三条命令：`version`、`help`、`run <engine> <case.dict>`，
背后是 **35 个引擎键**的注册表（`steady · transient · nodal · twofluid · pvt ·
3d-{scalar-transport,simple,piso,vof,compressible,dpm,p1,combustion,combustion-detailed,qmom,
mixture-pbm,cht,ale,les,rsm,melting,cavitation,radiation-do,reconstruction,parallel,dynamic-mesh,
adaptive-refine,mesh,backend,mpi-linear-solver,petsc-distributed} ·
coupled{,-transient,-multi,-transient-multi}`）。

CLI **不含任何物理**：它把引擎键映射到 C++ 二进制名，按 `$CHUANFLOW_BIN_DIR/<exe>`（单目录）或
`PATH` 查找，把 case 字典原样透传，并回传退出码。未知引擎键会打印可接受集合并以 `2` 退出，
找不到可执行文件以 `127` 退出。由于 CMake 把二进制分放在各模块目录
（`build/src/1d/apps`、`build/src/3d/apps` …），`CHUANFLOW_BIN_DIR` 需指向目标引擎所在目录，
或把这些目录加入 `PATH`。

**Python**（`CHFLOW_WITH_PYTHON=ON` 时构建，模块名 `chflow_core`，由 `python/chflow` 包再导出）

```python
import sys; sys.path[:0] = ["python", "build/src/bindings"]
from chflow import (load_network, load_steady_controls, solve_steady_network,
                    load_flash_case, tp_flash, run_transient, load_transient_case)

deck = "tests/cases/steadyAnnulus/case.dict"
res  = solve_steady_network(load_network(deck), load_steady_controls(deck))

case  = load_flash_case("tests/cases/pvtThreePhase/case.dict")
flash = tp_flash(case.feed, case.temperature, case.pressures[0])
print(flash.vapor_fraction, flash.liquid_mass_density, flash.converged)
```

再导出 **61 个符号**（36 个类型 + 25 个函数：`tp_flash`、`bubble_pressure`、
`peng_robinson_state`、`liquid_density_table`、`load_flash_case`、`load_network`、
`solve_steady_network`、`run_transient`、`solve_nodal_analysis`、`solve_coupled_case`、
`solve_p1_case`、`churchill_friction`、`beggs_brill_pattern`、`hydrate_kinetics_step`、
`vlp_bottom_hole_pressure` …），另有覆盖 3D 的 app 级绑定（`solve_vof_case`、`solve_les_case`、
`solve_rsm_case`、`solve_dpm_case`、`solve_qmom_case`、`solve_mixture_pbm_case`、
`solve_combustion_case`、`solve_melting_case`、`solve_radiation_case`、`solve_ale_case` …）。

> 注意：**Python 面明显窄于内核面**。103 个可执行文件暴露数百个块与键，而可调用入口只有上述
> 路径；嘴流、段塞捕集器、气举优化、历史拟合等点元与优化族仍需走 case 字典或
> `python/` 下的工具脚本（`chflow/history_match.py`、`gradient_match.py`、
> `transient_adjoint.py`、`twofluid_adjoint.py`）。

**GUI（Tauri 2）**：专业 CAE 四栏工作台——项目树 / 多标签视口（管网拓扑 + 1D 线云图、
3D 场视图直接渲染内核 `.vtu`、1D↔3D 耦合视图、case 字典）/ 属性面板 / 底部日志·曲线·收敛。
SI ↔ 油田单位即时切换、后台求解可随时中断、实时解析内核输出（收敛、Courant、残差、账本）、
21 个算例模板、18 个 3D 引擎、结果导出 CSV/PNG、流动保障风险面板、OLGA 风格关键词检索。
前端零 npm 依赖。

```bash
cd gui && cargo tauri dev        # 开发壳
bash gui/package_app.sh          # 打包 macOS .app
```

---

## 测试与工程纪律

唯一回归入口 `ctest --test-dir build`：

| 分组 | 数量 | 断言内容 |
| --- | --- | --- |
| `verify.*` | 576 | 由 case 字典驱动的全链路物理账本 |
| `<module>.unit` | 21 | 库级单元测试（kernel / linear / network / transient / twoFluid / nodal / pvt / piso / mrf / cyclic / aleSolver / realGas / gmshMesh / turbulence / gradient / vof / plic / coupling …） |
| `cli.*` | 4 | 分发、输出透传、缺内核报错 |
| `gui.*` | 5 | Rust 单测与构建、前端逻辑、DOM 冒烟、真内核 GUI |
| **合计** | **644** | 本机实测配置：MPI 可用、GUI 测试启用、`CHFLOW_WITH_PYTHON=OFF` |

无 MPI 的机器上四个分布式套件（`verify.mpiLinearSolver`、`verify.mpiFlowSolver`、
`verify.mpiPisoSolver`、`verify.mpiScalingSmoke`）不注册，同一棵树跑 **599/599**；
`verify.p1StructurePolyAmr` 的串行腿两种配置都在册。

`python.*`（约 18 项）在启用 Python 绑定的独立构建目录里另计，不含在上述 617 之内——报数时务必连同 configure 参数一起写。

`verify.*` **不是** golden-file diff：每个 checker 从 case 自己**重推物理**（闭式解、独立
Python/`Fraction` 实现、离散守恒恒等式如 `f·Re = 64`、`Σα·dx` 不变量、Kirchhoff 节点连续、
面积加权通量守恒到机器精度、`∫S + ∮q·n = 0`），并断言越界声明必须**大声拒收**。新增增量里约
断言载体是 527 个 `tests/check_*.py`：其中 519 个包含拒收路径断言（越界声明必须非零退出，不得静默回退），257 个在 checker 内部复推守恒式或闭式解。

让这 617 项有意义的四条家规：

- 新行为必须 **opt-in**，未声明档输出**逐字节不变**（孪生臂验证）；
- 内核不得回读自己打印的报表——账本只对 case 字典闭合；
- 「支持」= 有测量证据，否则拒收或写进[已知差距](#已知差距)；
- GUI 用**真实桌面交互**验证（键入、点击、截图、真内核子进程），不用无头替身。

---

## 性能台账

`tests/benchmarks/scaling3d.tsv`（Intel i7-8750H macOS，6 核 / 12 线程，16 GB；串行阶梯为单进程、不含 GUI）：

| 单元数 | 每步耗时 | ns / 单元 / 步 |
| --- | --- | --- |
| 1 · 10⁴ | 0.147 s | 1.47 · 10⁴ |
| 1 · 10⁵ | 2.561 s | 2.56 · 10⁴ |
| 4 · 10⁵ | 12.656 s | 3.16 · 10⁴ |
| 1 · 10⁶ | 26.727 s | 2.67 · 10⁴ |

实测标度指数 **1.13**（O(N) 工作量 + O(N^⅓) CG 迭代的预期带 1.0–1.4 之内）；分解簿记随 rank 数
按设计增长（halo 占比 2 rank 2.0 % → 16 rank 4.2 %，负载 spread = 0）。

**真实多 rank 墙钟（5.660）**：`mpiexec -n {1,2,4,8} chflow-3d-mpi-piso`，固定 128,000 单元通道，
1 步 vs 10 步差分消去建网成本（OpenMPI 5.0.6，安静机器，`--bind-to none --use-hwthread-cpus`）：

| rank 数 | 每步耗时 | 加速比 | 效率 |
| --- | --- | --- | --- |
| 1 | 1.311 s | 1.00 | 100 % |
| 2 | 1.369 s | 0.96 | 48 % |
| 4 | 1.138 s | 1.15 | 29 % |
| 8 | 1.102 s | 1.19 | 15 % |

驱动对每条腿**断言**跨 rank 物理一致（converged、`contErr < 1e-8`——实测全 rank ≈ 2.1 · 10⁻¹¹——
以及多 rank 必有真实 halo 流量）；计时只记录、不断言。如实读这些数字：在这个规模上，分布式 PISO
在这台 6 核笔电上是通信受限的——2 rank 反而比 1 rank 慢，最好成绩是 8 rank（骑 SMT 线程）的
1.19×。halo / Gauss–Seidel 扫描通信的剖析是公开待办，不是被藏起来的短板。`decomp`/`weak` 行
仍是单进程对分解机制的簿记。

**仍未测**：带完整物理的工业规模 3D、分布式湍流/多相、以及与商业软件的运行时间对比。

---

## 验证状态

- **解析锚点——强**。精确层流解（Poiseuille、Buckingham、Rabinowitsch、Fredrickson–Bird、
  矩形 Fourier 级数）、发表算例复现到 1e-12（Lohrenz–Bray–Clark、Wilson–Thomas Eq.15/16、
  Guo–Lyons–Ghalambor 阀平衡、Thornhcser 喷射泵闭式）、守恒恒等式到机器精度。
- **独立数值重推——强**。同一量用第二种方法再算一遍：自适应 Simpson 求积、二维有限差分
  Poisson + Richardson、tangent-linear 与中心差分梯度、剖面积分。
- **发表实验/现场数据——仍是最弱一环，但已不再空白**。现有两套：WASP 18.5 km 现场管线 **5 个压降点**（单压力单几何），以及 `tests/external/nikuradse1933/nikuradse1933.csv`——**362 行逐行可溯源**（NACA TM 1292 表 2–8 美国政府作品 → PMLB `nikuradse_1`）；`verify.externalNikuradse1933` 按每个实测压降驱动稳态管网并要求落在数据点上（完全粗糙平台 f 最差偏差 +3.4%、均值 +0.85%——Churchill k/3.7D 对 Nikuradse 2log(r/k)+1.74 的已知偏移，记录不拟合——另有精确层流 64/Re 锚）。水合物、蜡、段塞频率等仍为**物理校准**而非实测。
- **商业软件对算——无**。仓库内没有任何 Pipesim / OLGA / Fluent 案列对比。

若用于决策级研究，请自行准备现场数据验证；欢迎把结果开成 issue，我们把它做成公开 `external` 基准。

---

## 已知差距

以下为 2026-12-28 对代码逐词实测所得（`grep` 覆盖 `src/`），不是愿景清单。

**三维内核 vs Fluent 形态**

- 91 个 `src/3d/apps` 可执行文件里只有 **≈34 个真带网格场推进**，其余是 0D 点元或工具；
  **点元能力 ≠ 求解器功能**，这是三维侧最大的结构性差距。
- Crank–Nicolson 为 opt-in：统一 theta 分裂（`fvm::ddtScheme` / `fvMatrix::beginCnSplit`，
  `schemes { cnTheta; }`）覆盖湍流、VOF 代数 alpha、空化 alpha、Euler–Euler
  alpha/湍流输运与 SIMPLE 瞬态动量（`simple { dt; }`）；能量走独立 `energy { cnTheta; }`、
  PISO 动量臂保留 `piso { cnTheta; }`。VOF geometric PLIC 拒收 `cnTheta < 1` 的 CN，
  SIMPLE `dt` 拒收耦合湍流/能量；无三阶时间格式。
- 全域 0 命中：soot；场级 NOx；喷雾注入粒径分布（`Rosin-Rammler` / `lognormal`）与锥角；
  LES 入口湍流合成；颗粒动理论（Gidaspow / Syamlal / KTGF，即流化床不可用）；
  Euler–Euler 硬限两相（`alphaL = 1 − alphaG`）；非平衡壁面函数；三维流场求解器的伴随 / 优化 / UQ
  超出冻结动量行 opt-in 的部分（`chflow-simple-foam` 只在层流常 ν 冻结行上定价 dJ/dν；湍流、
  能量、物性、多孔、旋转系、体力臂全部拒收；稳态线性标量输运 app 与冻结 SIMPLE 动量行是仅有的
  两个 `objective`/`adjoint`/`uq` 表面）。
- 能量方程可选变密度浮力与逐格变物性（保守焓：容量通量 `phi·(rho cp)_up`、面调和 kappa、仅
  implicit Euler），`energy { pRgh true; }` 把分层柱静水头移出求解压力；压力-速度耦合仍是不可压
  投影（无低马赫压力方程）。`cf_pvt` 物性适配器已下沉为 cf3d 侧库 `cf3d_pvt`
  （`src/3d/pvt/PvtProperties.h` + `src/3d/pvt/PvtProperties.cpp`，实现 `IProperties`/`IEnergyFluid`/
  `IDensityFromPressure`），`cf3d` 本体仍不链流体库；可压 app 的 PR 闭式（`RealGasEos.h`）与
  多相各相物性仍是分开的接线。
- §5.718（P0-1b）在 `chflow-3d-mpi-piso` 解禁 opt-in `turbulence { model kEpsilon; }`（逐步顺序与串行 correctTurbulence 一致：Gauss linear 应变率、逐 owned 壁面律壁层、k/eps 隐式破坏输运、壁面平衡、逐面调和 nutFace；动量扩散改逐面 `nu + harmonic(nut)`，缺省无 `turbulence{}` 仍逐字节不变）；`verify.mpiPisoTurbulence` 26 条实测 np=1/2/4 聚合场 p ≤ 2.5e-9、k ≤ 4.3e-11、eps ≤ 1.1e-9、nut ≤ 6.5e-13，逐壁面格 nut=κ·uTau·y 相对误差 ≤ 5.1e-14，halo 槽逐位一致；其余湍流族模型、wallFunction false、energy+turbulence 响亮拒收。§5.716（P0-1）解禁 opt-in `energy{}`（常物性标量对流-扩散 + Boussinesq 浮力回灌动量，热边界 `T`/`heatFlux`/`TType` 与串行键名一致，缺省无 `energy{}` 时 stdout 与 8 列场逐字节不变）；`verify.mpiPisoEnergy` 77 条实测 np=1/2/4 场差 ≤4.47e-9 K、余弦衰减模态与离散 Neumann Laplacian 解析因子误差 ≤2.33e-12 K；变物性/可变密度浮力/`pRgh`/相变/耗散等响亮拒收。MPI 仍无湍流/多孔分布式物理与 GPU 实机验证；128k 单元墙钟台账（`tests/benchmarks/scaling3d.tsv`）实测 diag 8 rank 1.189×、gamg 因 rank 0 汇总广播成本在 128k 上仅 0.322×，故工业并行仍以分布式粗层重构为前置。
- MPI 仅覆盖层流单相不可压 SIMPLE/PISO 与标量 halo 输运；分布式 PISO 压力 Poisson 新增 opt-in
  域内 AMG 块 Jacobi 预条件（`piso { pressurePreconditioner amg; }`，`verify.mpiPisoAmg`，np=1/2/4 下 CG 迭代 5/25/65 对 diag 179，128 单元 started channel），每 rank 在 owned 主子矩阵上建聚合 AMG、同稀疏模式跨步刷新，外层仍是分布式 CG；§5.715 另增 opt-in `piso { pressurePreconditioner gamg; }`（`verify.mpiPisoGamg`）：rank 0 汇总细层 CSR 建**单一全局聚合层次**，界面优先播种使最细聚合跨 rank（np=2/4 下 32 个跨 rank 聚合），`MPI_Allreduce` 限制、粗层按全局聚合区间分布平滑（粗算子各 rank 复制）、**全局最粗层稠密 Cholesky 直接解**；1024 单元槽道 np=1/2/4 下 CG 迭代 116/120/123（比 1.06），域内 amg 为 100/185/205、diag 约 494。仍无 turbulence/porous 分布式物理（§5.716 已解禁常物性 energy）、无 GPU 实机验证，粗层算子仍是各 rank 复制且层次构建在 rank 0（非分布式 CSR 粗层）。分布式 AMR 决策/迁移已有（`chflow-3d-mpi-amr`），但细化算子仍在 rank 0 执行。串行聚合 AMG 有同机墙钟台账
  （`tests/data/amg_speedup_ledger.tsv`、`verify.amgSpeedup`：61k–128k 单元 PISO 槽道 1.05–1.13×，迭代数约 0.11–0.17×）。
- 前处理断链：Gmsh ASCII / OpenFOAM ASCII 之外新增**平面面片 STEP B-rep 子集**导入
  （`chflow-3d-brep-import`：PLANE+LINE 的 `MANIFOLD_SOLID_BREP` → 耳切三角化 ASCII STL；
  曲面、孔、非直线边响亮拒收）；Fluent legacy ASCII `.cas` 已有校验型读取骨架
  （§5.735 `chflow-3d-fluent-cas` 报告网格摘要）但求解器侧网格转换未做；
  非共形界面只支持平面 1:2 单界面（Schur 补）；棱柱需三角面片输入。
- 未随包提供工业规模算例：`tests/meshes` 最大网格文件 7.5 KB，GUI 实测均在 100–1000 单元上。

**一维 vs Pipesim / OLGA**

- 全耦合块 Newton 只吃理想气体单管：`phaseThermal`、`htc`、`formation`、`hydrate`、`wax`、
  真实气体、黑油、非隐式传质、鞍点等 14 类声明在块内被拒。
- 持液率输运仍受显式 CFL 限制，分布式模型没有全隐式自适应刚性积分器。
- 稳态热-水力单体求解只在子域成立（壁面换热 / JT / 换热器行被拒），温度反馈大体仍是顺序式。
- 气举阀波纹管动力学、间歇喷发激励、容积式泵上下冲程不对称仍属在册边界。

**耦合**

- 3D 伙伴块尚不能是 VOF 或 Euler–Euler 区（`src/coupling` 内 0 命中）；界面换热仍是单边集总；
  两侧都不能用 MPI。

**产品 / GUI**

- GUI 按名引用 103 个可执行文件中的 **28 个**，其余 75 个没有面板，且不含任何 `*-mpi-*` 目标，也不含
  `chflow-3d-parallel`，并行只能命令行启动；网格页会写 `decompose{}` 块，但前端从不
  调用 `mpiexec`——分区在界面里**只可声明、不可执行**。
- 1D 内核声明词约 **29 %（284 采样中 81 个）无面板**，只能在字典页手改，含 `slugCatcher`、
  `monolithic`、`sachdeva`、`checkpoint`、`demisters`、`heaters`、`expanders`、`vessel`、
  `multiCase`。
- 无 Pipesim / OLGA / Fluent 案列导入（Fluent 仅导出）；无批量/敏感性分析界面；打包仅 macOS
  且 ad-hoc 签名（未公证），无 Windows/Linux 安装包。
- 英文文档只有本 README；内核说明与全部 §5.x 日志为中文。

---

## 目录结构

```
src/{common,pvt,1d,3d,coupling,bindings}   C++20 内核库与 app 可执行文件
cli/                                       Rust 分发器
gui/                                       Tauri 2：Rust 宿主 + frontend/dist 零依赖前端
python/                                    chflow 包 + 伴随 / 历史拟合工具
tests/cases/<name>/case.dict               561 份算例
tests/checkers/verify.<name>.py            独立物理重推 checker
tests/benchmarks/*.tsv                     规模、物性、GUI、并行台账
scripts/{ci,gpu,archive}                   覆盖率、ASan、净化器、Kokkos、批处理
```

---

## 参与贡献

欢迎 Issue、Discussion 与 PR。当前**最缺**的不是新模型族，而是：允许公开的**实测数据**，以及
真实几何的**网格 / CAD 导入报告**。

1. `cmake -S . -B build && cmake --build build -j && ctest --test-dir build -j6` 必须全绿。
2. 新行为需 opt-in 键 + 逐字节不变的孪生臂 + 大声拒收路径 + 从 case 重推的 checker。
3. 在 [`CHANGELOG.md`](CHANGELOG.md) 追加 `§5.xxx` 条目（中文单段超长条目：问题、键、守住的律、
   拒收纪律、实测数字）。
4. commit 标题 `5.NNN (<批次>): <摘要>`，正文 3–5 段英文说明。
5. 同一工作树同一时刻只允许一个 writer；不要把无关改动混进增量。

适合上手：从中文能力清单抽取英文用户手册、贡献一个外部基准算例，或剖析分布式 PISO 的
halo / GS 扫描通信（`tests/benchmarks/scaling3d.tsv` 的真实多 rank 阶梯标出了并行效率的去向）。

## 文档索引

| 文档 | 语言 | 内容 |
| --- | --- | --- |
| [`README.md`](README.md) | en | 国际版主入口 |
| 本文件 | zh | 中文主入口 |
| [`CHANGELOG.md`](CHANGELOG.md) | zh | §5.1 – §5.659 增量日志：物理、键、实测锚点 |
| [`DEV_PLAN_P0_P1.md`](DEV_PLAN_P0_P1.md) | zh | P0 / P1 任务卡与验收口径 |
| [`GAP_AUDIT_2026-12-16.md`](GAP_AUDIT_2026-12-16.md) | zh | 代码级缺口审计与仍开放表 |
| [`产品定位符合性排查.md`](产品定位符合性排查.md) | zh | 定位符合性排查 + GUI 实测清单 |
| [`scripts/gpu/README.md`](scripts/gpu/README.md) | zh | Kokkos / GPU 路线与本机构建说明 |

## 免责、许可、引用

- ChuanFlow **借鉴 OpenFOAM 有限体积框架的设计思路**（网格 / 场 / 离散的组织方式），
  **不包含任何 OpenFOAM 源码**，也不是其衍生作品。OpenFOAM® 是 OpenFOAM Foundation 的商标，
  本项目与 OpenFOAM Foundation、ESI Group 无关联。Pipesim、OLGA、Fluent 均为各自所有者的商标，
  此处仅作为能力对标提及。
- **许可**：Apache-2.0，见 [LICENSE](LICENSE)。
- **版本**：`0.1.0` 预发布。case 键位与 API 可能变动；我们真正承诺保持的是「未声明即逐字节不变」。
- 目标服务国内油气与能源行业多相流仿真需求，开源共建，欢迎高校与工业用户提交算例、模型与 PR。
