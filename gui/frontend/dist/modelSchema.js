/**
 * §5.726 (MSCHEMA) — GUI 与内核统一模型 Schema.
 *
 * One table states, for every field of the editor model, the kernel dictionary
 * destination it owns:
 *
 *   block === null  ->  a FLAT key on the pipe entry (`pipes { P { key ...; } }`)
 *   block === 'x'   ->  a key inside the kernel nested/top-level block `x`
 *                       (dotted paths like 'separators.fluid.blackoil' walk
 *                       the nested dictionary the serializer writes)
 *   key === '<name>' -> the field's VALUE is the key itself (tracerInjection
 *                       emits `tracerInjection { NAME 1; }`)
 *
 * The GUI model keeps flat numbers (`jetNozzleArea`, `controllerKp`, ...)
 * because the property grid is a flat number list; the kernel grammar is
 * nested blocks with its own key spellings. This module is the single place
 * where the two vocabularies meet. `editor.js` consults it before emitting a
 * flat device key (only schema-flat fields go into the pipe entry; point-
 * element fields exist ONLY inside their point-element block), and
 * `tests/check_gui_model_schema.py` (verify.guiModelSchema) checks every
 * destination key/block against the kernel source files line by line.
 *
 * Kind tags are documentation for the panel/tests:
 *   num  finite scalar, word  bare token, flag 0/1 switch, list ( ... ),
 *   name a dictionary key name chosen by the user.
 */

export const MODEL_SCHEMA_VERSION = 1;

/** Pipe model field -> kernel destination. */
export const PIPE_DEST = {
  // ---- geometry + per-pipe correlations / rheology (flat pipe keys) ------
  from: { block: null, key: 'from', kind: 'word' },
  to: { block: null, key: 'to', kind: 'word' },
  length: { block: null, key: 'length', kind: 'num' },
  diameter: { block: null, key: 'diameter', kind: 'num' },
  roughness: { block: null, key: 'roughness', kind: 'num' },
  elevation: { block: null, key: 'elevation', kind: 'num' },
  correlation: { block: null, key: 'correlation', kind: 'word' },
  flowPattern: { block: null, key: 'flowPattern', kind: 'num' },
  flowPatternMap: { block: null, key: 'flowPatternMap', kind: 'word' },
  hbGriffith: { block: null, key: 'hbGriffith', kind: 'word' },
  flowIndex: { block: null, key: 'flowIndex', kind: 'num' },
  consistency: { block: null, key: 'consistency', kind: 'num' },
  yieldStress: { block: null, key: 'yieldStress', kind: 'num' },

  // ---- basic pipe equipment (M5 + P0 valve family) -----------------------
  valve: { block: null, key: 'valve', kind: 'num' },
  pumpHead: { block: null, key: 'pumpHead', kind: 'num' },
  pumpRate: { block: null, key: 'pumpRate', kind: 'num' },
  pumpShutoffHead: { block: null, key: 'pumpShutoffHead', kind: 'num' },
  pumpStages: { block: null, key: 'pumpStages', kind: 'num' },
  pumpSpeed: { block: null, key: 'pumpSpeed', kind: 'num' },
  fcv: { block: null, key: 'fcv', kind: 'num' },
  blockValve: { block: null, key: 'blockValve', kind: 'flag' },
  checkValve: { block: null, key: 'checkValve', kind: 'flag' },
  valveCloseStart: { block: 'valveClose', key: 'start', kind: 'num' },
  valveCloseEnd: { block: 'valveClose', key: 'end', kind: 'num' },
  closedK: { block: 'valveClose', key: 'closedK', kind: 'num' },

  // ---- native steady pipe equipment (network.cpp flat keys) --------------
  pumpGasFraction: { block: null, key: 'pumpGasFraction', kind: 'num' },
  pumpIntakePressure: { block: null, key: 'pumpIntakePressure', kind: 'num' },
  liftDomePressure: { block: null, key: 'liftDomePressure', kind: 'num' },
  liftAreaRatio: { block: null, key: 'liftAreaRatio', kind: 'num' },
  liftSpringPressure: { block: null, key: 'liftSpringPressure', kind: 'num' },
  liftDischargeCoeff: { block: null, key: 'liftDischargeCoeff', kind: 'num' },
  liftKappa: { block: null, key: 'liftKappa', kind: 'num' },
  rodPlungerDiameter: { block: null, key: 'rodPlungerDiameter', kind: 'num' },
  rodStrokeLength: { block: null, key: 'rodStrokeLength', kind: 'num' },
  rodStrokesPerMinute: { block: null, key: 'rodStrokesPerMinute', kind: 'num' },
  rodDiameter: { block: null, key: 'rodDiameter', kind: 'num' },
  rodLength: { block: null, key: 'rodLength', kind: 'num' },
  rodYoungModulus: { block: null, key: 'rodYoungModulus', kind: 'num' },
  rodDensity: { block: null, key: 'rodDensity', kind: 'num' },
  pressureRatio: { block: null, key: 'pressureRatio', kind: 'num' },
  shutoffRatio: { block: null, key: 'shutoffRatio', kind: 'num' },
  ratedRate: { block: null, key: 'ratedRate', kind: 'num' },
  polytropicEfficiency: { block: null, key: 'polytropicEfficiency', kind: 'num' },
  kappa: { block: null, key: 'kappa', kind: 'num' },
  specificGasConstant: { block: null, key: 'specificGasConstant', kind: 'num' },
  compressibility: { block: null, key: 'compressibility', kind: 'num' },

  // ---- E4 point elements (keys exist ONLY inside their blocks) -----------
  jetNozzleArea: { block: 'jetPumps', key: 'nozzleArea', kind: 'num' },
  jetThroatArea: { block: 'jetPumps', key: 'throatArea', kind: 'num' },
  jetThroatLength: { block: 'jetPumps', key: 'throatLength', kind: 'num' },
  jetFrictionFactor: { block: 'jetPumps', key: 'frictionFactor', kind: 'num' },
  jetMotiveRate: { block: 'jetPumps', key: 'motiveRate', kind: 'num' },
  jetSuctionPressure: { block: 'jetPumps', key: 'suctionPressure', kind: 'num' },
  jetSuctionRate: { block: 'jetPumps', key: 'suctionRate', kind: 'num' },
  jetDischargePressure: { block: 'jetPumps', key: 'dischargePressure', kind: 'num' },
  pcpCavitiesPerRev: { block: 'pcpPumps', key: 'cavitiesPerRev', kind: 'num' },
  pcpCavityVolume: { block: 'pcpPumps', key: 'cavityVolume', kind: 'num' },
  pcpRpm: { block: 'pcpPumps', key: 'rpm', kind: 'num' },
  pcpSlip: { block: 'pcpPumps', key: 'slip', kind: 'num' },
  pcpPressureRise: { block: 'pcpPumps', key: 'pressureRise', kind: 'num' },
  pcpDischargePressure: { block: 'pcpPumps', key: 'dischargePressure', kind: 'num' },
  pcpIntakePressure: { block: 'pcpPumps', key: 'intakePressure', kind: 'num' },
  pglGasVolumePerCycle: { block: 'plungerGasLifts', key: 'gasVolumePerCycle', kind: 'num' },
  pglReferencePressure: { block: 'plungerGasLifts', key: 'referencePressure', kind: 'num' },
  pglGasDensityAtReference: { block: 'plungerGasLifts', key: 'gasDensityAtReference', kind: 'num' },
  pglCyclePeriod: { block: 'plungerGasLifts', key: 'cyclePeriod', kind: 'num' },
  pglOpenWindow: { block: 'plungerGasLifts', key: 'openWindow', kind: 'num' },
  pglReleaseDepth: { block: 'plungerGasLifts', key: 'releaseDepth', kind: 'num' },
  pglCasingSurfacePressure: { block: 'plungerGasLifts', key: 'casingSurfacePressure', kind: 'num' },
  pglTubingSurfacePressure: { block: 'plungerGasLifts', key: 'tubingSurfacePressure', kind: 'num' },
  pglLiquidDensity: { block: 'plungerGasLifts', key: 'liquidDensity', kind: 'num' },
  pglDomePressure: { block: 'plungerGasLifts', key: 'liftDomePressure', kind: 'num' },
  pglAreaRatio: { block: 'plungerGasLifts', key: 'liftAreaRatio', kind: 'num' },
  pglSpringPressure: { block: 'plungerGasLifts', key: 'liftSpringPressure', kind: 'num' },
  pglPortDiameter: { block: 'plungerGasLifts', key: 'liftPortDiameter', kind: 'num' },
  pglDischargeCoeff: { block: 'plungerGasLifts', key: 'liftDischargeCoeff', kind: 'num' },
  pglKappa: { block: 'plungerGasLifts', key: 'liftKappa', kind: 'num' },
  sepFeedRate: { block: 'separators', key: 'feedRate', kind: 'num' },
  sepPressure: { block: 'separators', key: 'pressure', kind: 'num' },
  sepTemperature: { block: 'separators', key: 'temperature', kind: 'num' },
  sepEfficiency: { block: 'separators', key: 'efficiency', kind: 'num' },
  sepDP: { block: 'separators', key: 'dP', kind: 'num' },
  sepGasGravity: { block: 'separators.fluid.blackoil', key: 'gasGravity', kind: 'num' },
  sepOilDensity: { block: 'separators.fluid.blackoil', key: 'oilDensity', kind: 'num' },
  sepGor: { block: 'separators.fluid.blackoil', key: 'gor', kind: 'num' },
  sepWaterCut: { block: 'separators.fluid.blackoil', key: 'waterCut', kind: 'num' },
  chokePhase: { block: 'chokes', key: 'phase', kind: 'word' },
  chokeArea: { block: 'chokes', key: 'area', kind: 'num' },
  chokeCd: { block: 'chokes', key: 'dischargeCoeff', kind: 'num' },
  chokePUp: { block: 'chokes', key: 'upstreamPressure', kind: 'num' },
  chokePDn: { block: 'chokes', key: 'downstreamPressure', kind: 'num' },
  chokeRho: { block: 'chokes', key: 'rho', kind: 'num' },
  chokeKappa: { block: 'chokes', key: 'kappa', kind: 'num' },
  chokeVaporP: { block: 'chokes', key: 'vaporPressure', kind: 'num' },
  apiChokeTheory: { block: 'apiChokes', key: 'theory', kind: 'word' },
  apiChokeGas: { block: 'apiChokes', key: 'phase', kind: 'word' },
  apiChokeDiameter: { block: 'apiChokes', key: 'diameter', kind: 'num' },
  apiChokePUp: { block: 'apiChokes', key: 'upstreamPressure', kind: 'num' },
  apiChokePDn: { block: 'apiChokes', key: 'downstreamPressure', kind: 'num' },
  apiChokeTUp: { block: 'apiChokes', key: 'upstreamTemperature', kind: 'num' },
  apiChokeGg: { block: 'apiChokes', key: 'gasSpecificGravity', kind: 'num' },
  apiChokeZ: { block: 'apiChokes', key: 'compressibility', kind: 'num' },
  apiChokeKappa: { block: 'apiChokes', key: 'kappa', kind: 'num' },
  apiChokeRho: { block: 'apiChokes', key: 'rho', kind: 'num' },
  apiChokeCd: { block: 'apiChokes', key: 'dischargeCoeff', kind: 'num' },
  tpChokeTheory: { block: 'twoPhaseChokes', key: 'theory', kind: 'word' },
  tpChokePUp: { block: 'twoPhaseChokes', key: 'upstreamPressure', kind: 'num' },
  tpChokeDiameter: { block: 'twoPhaseChokes', key: 'diameter', kind: 'num' },
  tpChokeGlr: { block: 'twoPhaseChokes', key: 'gasLiquidRatio', kind: 'num' },
  mpGvfGrid: { block: 'multiphasePumpMaps', key: 'gvfGrid', kind: 'list' },
  mpFnGrid: { block: 'multiphasePumpMaps', key: 'fnGrid', kind: 'list' },
  mpFlow: { block: 'multiphasePumpMaps', key: 'flow', kind: 'list' },
  mpDp: { block: 'multiphasePumpMaps', key: 'dp', kind: 'list' },
  mpPower: { block: 'multiphasePumpMaps', key: 'power', kind: 'list' },
  mpOperatingGvf: { block: 'multiphasePumpMaps', key: 'operatingGvf', kind: 'num' },
  mpOperatingFn: { block: 'multiphasePumpMaps', key: 'operatingFn', kind: 'num' },

  // ---- thermal pipe properties (flat keys + insulation / heatExchanger) --
  jouleThomson: { block: null, key: 'jouleThomson', kind: 'num' },
  jouleThomsonEos: { block: null, key: 'jouleThomson', kind: 'word' },
  jouleThomsonEosSrk: { block: null, key: 'jouleThomson', kind: 'word' },
  wallHeatTransfer: { block: null, key: 'wallHeatTransfer', kind: 'num' },
  wallHeatTransferSegments: { block: null, key: 'wallHeatTransferSegments', kind: 'list' },
  wallModel: { block: null, key: 'wallModel', kind: 'word' },
  wallTemperature: { block: null, key: 'wallTemperature', kind: 'num' },
  surfaceTemperature: { block: null, key: 'surfaceTemperature', kind: 'num' },
  geothermalGradient: { block: null, key: 'geothermalGradient', kind: 'num' },
  heatCapacity: { block: null, key: 'heatCapacity', kind: 'num' },
  insulInnerRadius: { block: 'insulation', key: 'innerRadius', kind: 'num' },
  insulThickness: { block: 'insulation', key: 'thickness', kind: 'list' },
  insulConductivity: { block: 'insulation', key: 'conductivity', kind: 'list' },
  insulOuterFilm: { block: 'insulation', key: 'outerCoefficient', kind: 'num' },
  hxType: { block: 'heatExchanger', key: 'type', kind: 'word' },
  hxCapacity: { block: 'heatExchanger', key: 'capacity', kind: 'num' },
  hxTemperature: { block: 'heatExchanger', key: 'temperature', kind: 'num' },
  hxPosition: { block: 'heatExchanger', key: 'absPosition', kind: 'num' },

  // ---- controllers {} (nested per pipe) ----------------------------------
  controllerType: { block: 'controllers', key: 'type', kind: 'word' },
  controllerKp: { block: 'controllers', key: 'kp', kind: 'num' },
  controllerKi: { block: 'controllers', key: 'ki', kind: 'num' },
  controllerKd: { block: 'controllers', key: 'kd', kind: 'num' },
  controllerSetpoint: { block: 'controllers', key: 'setpoint', kind: 'num' },
  controllerMode: { block: 'controllers', key: 'mode', kind: 'num' },
  controllerBias: { block: 'controllers', key: 'bias', kind: 'num' },
  controllerMinSignal: { block: 'controllers', key: 'minSignal', kind: 'num' },
  controllerMaxSignal: { block: 'controllers', key: 'maxSignal', kind: 'num' },
  controllerMaxChange: { block: 'controllers', key: 'maxChange', kind: 'num' },
  controllerOpeningTime: { block: 'controllers', key: 'openingTime', kind: 'num' },
  controllerClosingTime: { block: 'controllers', key: 'closingTime', kind: 'num' },
  controllerManualOutput: { block: 'controllers', key: 'manualOutput', kind: 'num' },
  controllerOpenMode: { block: 'controllers', key: 'openMode', kind: 'word' },
  controllerDelay: { block: 'controllers', key: 'delay', kind: 'num' },
  controllerReset: { block: 'controllers', key: 'reset', kind: 'num' },
  controllerSecondary: { block: 'controllers', key: 'secondary', kind: 'word' },
  controllerMinSetpoint: { block: 'controllers', key: 'minSetpoint', kind: 'num' },
  controllerMaxSetpoint: { block: 'controllers', key: 'maxSetpoint', kind: 'num' },
  controllerHighFrom: { block: 'controllers', key: 'highFrom', kind: 'word' },
  controllerLowFrom: { block: 'controllers', key: 'lowFrom', kind: 'word' },
  controllerInitialController: { block: 'controllers', key: 'initialController', kind: 'word' },
  controllerLowLimit: { block: 'controllers', key: 'lowLimit', kind: 'num' },
  controllerHighLimit: { block: 'controllers', key: 'highLimit', kind: 'num' },
  controllerFunction: { block: 'controllers', key: 'function', kind: 'word' },
  controllerInput: { block: 'controllers', key: 'input', kind: 'word' },
  controllerMeasure: { block: 'controllers', key: 'measure', kind: 'word' },
  controllerPmcasWindow: { block: 'controllers', key: 'pmcas', kind: 'num' },
  controllerSelectionMode: { block: 'controllers', key: 'selectionMode', kind: 'word' },
  controllerAmp1: { block: 'controllers', key: 'amp1', kind: 'num' },
  controllerAmp2: { block: 'controllers', key: 'amp2', kind: 'num' },
  controllerNormRange: { block: 'controllers', key: 'normRange', kind: 'num' },
  controllerRangeCheck: { block: 'controllers', key: 'rangeCheck', kind: 'word' },
  controllerTableX: { block: 'controllers', key: 'tableX', kind: 'list' },
  controllerTableY: { block: 'controllers', key: 'tableY', kind: 'list' },
  controllerRhoSurface: { block: 'controllers', key: 'rhoSurface', kind: 'num' },
  controllerOutputUnit: { block: 'controllers', key: 'outputUnit', kind: 'word' },
  controllerCoefficients: { block: 'controllers', key: 'coefficients', kind: 'list' },

  // ---- leak {} + tracerInjection {} --------------------------------------
  leakOn: { block: 'leak', key: 'on', kind: 'flag' },
  leakDiameter: { block: 'leak', key: 'diameter', kind: 'num' },
  leakDischargeCoeff: { block: 'leak', key: 'Cd', kind: 'num' },
  tracerInjection: { block: 'tracerInjection', key: '<name>', kind: 'name' },
};

/** Case-level sections the GUI model owns (same shape as PIPE_DEST). */
export const NODE_DEST = {
  pressure: { block: null, key: 'pressure', kind: 'num' },
  volume: { block: null, key: 'volume', kind: 'num' },
  bulkModulus: { block: null, key: 'bulkModulus', kind: 'num' },
  liquidFraction: { block: null, key: 'liquidFraction', kind: 'num' },
};
export const SOURCE_DEST = {
  node: { block: null, key: 'node', kind: 'word' },
  rate: { block: null, key: 'rate', kind: 'num' },
};
export const FLUID_DEST = {
  rho: { block: null, key: 'rho', kind: 'num' },
  mu: { block: null, key: 'mu', kind: 'num' },
};
export const TIME_DEST = {
  dt: { block: null, key: 'dt', kind: 'num' },
  endTime: { block: null, key: 'endTime', kind: 'num' },
  reportEvery: { block: null, key: 'reportEvery', kind: 'num' },
};

/** Top-level blocks the serializers can emit (checked against the kernels). */
export const STEADY_TOP_BLOCKS = [
  'fluid', 'nodes', 'pipes', 'sources', 'time', 'tracers',
  'jetPumps', 'pcpPumps', 'plungerGasLifts', 'separators',
  'chokes', 'apiChokes', 'twoPhaseChokes', 'multiphasePumpMaps',
];
export const TRANSIENT_TOP_BLOCKS = ['fluid', 'nodes', 'pipes', 'sources', 'time', 'tracers'];

/** Blocks the GUI writes to pick the engine; no kernel dictionary read. */
export const SERIALIZER_ONLY_TOP_BLOCKS = ['solver'];

/** Every pipe model field the schema knows. */
export const PIPE_MODEL_FIELDS = Object.keys(PIPE_DEST);

/** Fields whose kernel destination is the flat pipe entry. */
export const FLAT_PIPE_FIELDS = PIPE_MODEL_FIELDS.filter(
  (k) => PIPE_DEST[k].block === null,
);

/** True when `field` is a flat pipe-entry key (safe to emit inside pipes{}). */
export function isFlatPipeField(field) {
  const d = PIPE_DEST[field];
  return !!d && d.block === null;
}

/** Kernel destination of a model field, or null when the schema has none. */
export function destinationOf(field) {
  return PIPE_DEST[field] || null;
}
