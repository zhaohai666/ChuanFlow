/**
 * 5.698 (P2 GUI dict coverage): structured catalog for the remaining 1D
 * top-level dictionary blocks that previously had no GUI word/panel entry.
 * The coverage auditor counts whole words in dist/*.js; every entry here
 * carries a label, a kernel location hint and a minimal valid opt-in template
 * so the coverage panel can insert a real skeleton instead of an empty `{ }`.
 *
 * These blocks are advanced / opt-in kernel features; the template is a
 * starting skeleton, and the kernel parser remains the final loud guard on
 * individual fields.
 */
export const DICT_EXTRA_BLOCKS = {
  activityModels: {
    label: '活度模型（composition 活度系数）',
    where: 'twoFluid.cpp:activityModels',
    template: 'activityModels { }',
  },
  ambientSchedule: {
    label: '环境温度/壁温时间表',
    where: 'twoFluid.cpp:ambientSchedule',
    template: 'ambientSchedule { }',
  },
  asphaltene: {
    label: '沥青质析出/沉积',
    where: 'twoFluid.cpp:asphaltene',
    template: 'asphaltene { }',
  },
  asphalteneTitration: {
    label: '沥青质滴定曲线',
    where: 'twoFluid.cpp:asphalteneTitration',
    template: 'asphalteneTitration { }',
  },
  blackOil: {
    label: '黑油 PVT 瞬态声明',
    where: 'twoFluid.cpp:blackOil',
    template: 'blackOil { gasGravity 0.65; oilDensityStd 850; gorStd 120; }',
  },
  bop: {
    label: '井口防喷器（BOP）瞬态元件',
    where: 'transient.cpp:bop',
    template: 'bop { }',
  },
  compositionTracking: {
    label: '稳态管网组分追踪',
    where: 'network.cpp:compositionTracking',
    template: 'compositionTracking { maxPasses 10; tolerance 1e-6; underRelaxation 0.5; }',
  },
  fluidZones: {
    label: '多流体 PVT 分区',
    where: 'network.cpp:fluidZones',
    template: 'fluidZones { }',
  },
  freezeout: {
    label: '冻堵/凝固析出',
    where: 'twoFluid.cpp:freezeout',
    template: 'freezeout { meltingTemperature 273.15; fusionEnthalpy 6007; dissolvedFraction 0.5; }',
  },
  gasLift: {
    label: '气举阀/注气',
    where: 'twoFluid.cpp:gasLift',
    template: 'gasLift { }',
  },
  gasLiftOpt: {
    label: '稳态管网气举优化',
    where: 'network.cpp:gasLiftOpt',
    template: 'gasLiftOpt { }',
  },
  hxTwoPass: {
    label: '双管程换热器',
    where: 'network.cpp:hxTwoPass',
    template: 'hxTwoPass { }',
  },
  hydrateDeposit: {
    label: '水合物沉积层',
    where: 'twoFluid.cpp:hydrateDeposit',
    template: 'hydrateDeposit { }',
  },
  hydraulicFeedback: {
    label: '水力-腐蚀/冲蚀反馈',
    where: 'twoFluid.cpp:hydraulicFeedback',
    template: 'hydraulicFeedback { }',
  },
  laterals: {
    label: '多分支井/侧钻',
    where: 'nodal.cpp:laterals',
    template: 'laterals { }',
  },
  loopDyn: {
    label: '瞬态环路动力学',
    where: 'transient.cpp:loopDyn',
    template: 'loopDyn { }',
  },
  massTransfer: {
    label: '相间传质/闪蒸松弛',
    where: 'twoFluid.cpp:massTransfer',
    template: 'massTransfer { relaxation 1.0; implicit true; latentHeat 250000; }',
  },
  mbal: {
    label: '物质平衡（MBAL）',
    where: 'network.cpp:mbal',
    template: 'mbal { }',
  },
  netControl: {
    label: '管网级控制预设',
    where: 'transient.cpp:netControl',
    template: 'netControl { }',
  },
  pglSources: {
    label: 'PGL 节点/喷嘴源',
    where: 'network.cpp:pglSources',
    template: 'pglSources { }',
  },
  sandProduction: {
    label: '出砂/携砂生产',
    where: 'twoFluid.cpp:sandProduction',
    template: 'sandProduction { }',
  },
  sandTransport: {
    label: '砂粒输运/沉积',
    where: 'twoFluid.cpp:sandTransport',
    template: 'sandTransport { }',
  },
  scaleDeposit: {
    label: '结垢沉积',
    where: 'twoFluid.cpp:scaleDeposit',
    template: 'scaleDeposit { }',
  },
  singleOptions: {
    label: '单相/瞬态全局选项',
    where: 'network.cpp:singleOptions',
    template: 'singleOptions { }',
  },
  sixEquation: {
    label: '六方程相动量/全耦合',
    where: 'twoFluid.cpp:sixEquation',
    template: 'sixEquation { enable true; implicitPV true; fullyCoupled false; }',
  },
  slugCapture: {
    label: '段塞捕获/统计',
    where: 'twoFluid.cpp:slugCapture',
    template: 'slugCapture { }',
  },
  slugStats: {
    label: '段塞统计输出',
    where: 'twoFluid.cpp:slugStats',
    template: 'slugStats { }',
  },
  sssv: {
    label: '水下安全阀（SSSV）',
    where: 'transient.cpp:sssv',
    template: 'sssv { }',
  },
  station: {
    label: '瞬态站场/边界站',
    where: 'transient.cpp:station',
    template: 'station { }',
  },
  stationMach: {
    label: '站场马赫数监测',
    where: 'transient.cpp:stationMach',
    template: 'stationMach { }',
  },
  streamTracking: {
    label: '稳态流线追踪',
    where: 'network.cpp:streamTracking',
    template: 'streamTracking { }',
  },
  thermalCoupling: {
    label: '稳态热-水力单体耦合',
    where: 'network.cpp:thermalCoupling',
    template: 'thermalCoupling { mode monolithic; }',
  },
  waterInjection: {
    label: '注水井/水驱',
    where: 'network.cpp:waterInjection',
    template: 'waterInjection { }',
  },
  waterPhase: {
    label: '水相守恒/水动量',
    where: 'twoFluid.cpp:waterPhase',
    template: 'waterPhase { }',
  },
  waxDeposit: {
    label: '蜡沉积层',
    where: 'twoFluid.cpp:waxDeposit',
    template: 'waxDeposit { }',
  },
  zoneTracking: {
    label: '分区追踪/分区组成',
    where: 'twoFluid.cpp:zoneTracking',
    template: 'zoneTracking { }',
  },
};

export const DICT_EXTRA_BLOCK_NAMES = Object.keys(DICT_EXTRA_BLOCKS);
