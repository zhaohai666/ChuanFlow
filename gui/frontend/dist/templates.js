/**
 * Built-in case template metadata for the 模板库 menu. The actual dictionary
 * text always comes from kernel-verified case files (CTest regression cases)
 * resolved by the Rust `case_templates` command — a template is by
 * construction a case the engine accepts, never a hand-typed guess.
 *
 * `tab` is the workspace tab a template opens into; `slug`/`coupled` mark the
 * templates that drive the animation / coupling views instead of the editor.
 * 3D templates additionally carry an `engine` key naming the member of the
 * 3D engine family (Rust `three_d_engines` registry, §5.181) that must run
 * them — a template whose dict has no piso{} block must never be submitted
 * to chflow-piso-foam (and vice versa).
 * Pure metadata + helper mapping, covered by node --test.
 */

/**
 * E1 (§5.181): the 3D engine family, mirrored from the Rust
 * THREE_D_FAMILY registry. Each row pairs a persistent engine key
 * (chflow.engines.v1 style) with the binary name and the template that
 * drives it; the Rust unit test `three_d_family_cases_are_all_registered_
 * templates` keeps both sides from drifting.
 */
export const THREE_D_FAMILY = [
  { key: 'threeD', bin: 'chflow-piso-foam', template: 'startedChannel', label: 'PISO 瞬态通道启动' },
  { key: 'threeDSimple', bin: 'chflow-simple-foam', template: 'poiseuilleChannel', label: 'SIMPLE 稳态泊肃叶通道' },
  { key: 'threeDVof', bin: 'chflow-vof', template: 'vofDroplet', label: 'VOF 液滴界面捕捉' },
  { key: 'threeDCompressible', bin: 'chflow-3d-compressible', template: 'compressibleNsSod', label: '可压缩 NS（Sod 激波管）' },
  { key: 'threeDScalar', bin: 'chflow-scalar-transport', template: 'advectionDiffusion', label: '标量对流-扩散' },
  { key: 'threeDDpm', bin: 'chflow-3d-dpm', template: 'dpmChannel', label: 'DPM 颗粒通道（单向耦合）' },
  { key: 'threeDP1', bin: 'chflow-3d-p1', template: 'radiationP1Slab', label: 'P1 辐射灰色介质板' },
  { key: 'threeDCombustion', bin: 'chflow-3d-combustion', template: 'combustionFixedOxidiser', label: '一步化学燃烧' },
  { key: 'threeDLes', bin: 'chflow-3d-les', template: 'lesSgs', label: 'LES 亚格子模型' },
  { key: 'threeDMelting', bin: 'chflow-3d-melting', template: 'meltingFront', label: '熔化前沿（相变）' },
  { key: 'threeDCavitation', bin: 'chflow-3d-cavitation', template: 'cavitationVenturi', label: 'Venturi 空化' },
  { key: 'threeDEulerEuler', bin: 'chflow-3d-euler-euler', template: '3dEulerEulerPvt', label: 'Euler-Euler 双流体（PVT 两相）' },
  { key: 'threeDRsm', bin: 'chflow-3d-rsm', template: 'rsmShear', label: 'RSM 雷诺应力（LRR）' },
  { key: 'threeDCht', bin: 'chflow-3d-cht', template: 'chtTwoLayer', label: 'CHT 共轭传热' },
  { key: 'threeDSliding', bin: 'chflow-3d-sliding-mesh', template: 'slidingMesh', label: '滑移网格' },
  { key: 'threeDOverset', bin: 'chflow-3d-overset', template: 'overset', label: 'Overset 重叠网格' },
  { key: 'threeDFsi', bin: 'chflow-3d-fsi', template: 'fsi', label: 'FSI 流固耦合' },
  { key: 'threeDAle', bin: 'chflow-3d-ale', template: 'aleTranslation', label: 'ALE 动网格' },
];

const THREE_D_BY_TEMPLATE = new Map(
  THREE_D_FAMILY.map((e) => [e.template, e.key]),
);

/**
 * The 1D↔3D coupling engine family, mirrored from the Rust COUPLED_FAMILY
 * registry. Splits along steady/transient × single-edge/multi-edge; each row
 * pairs a persistent engine key with its binary and the verified CTest case
 * that drives it. The Rust `coupled_engines` command and the node guard test
 * keep both sides from drifting.
 */
export const COUPLED_FAMILY = [
  { key: 'coupled', bin: 'chflow-coupled-1d3d', template: 'coupled1d3d', label: '1D↔3D 稳态单边耦合（单 3D 块对接）' },
  { key: 'coupledTransient', bin: 'chflow-coupled-1d3d-transient', template: 'transientCoupled1d3d', label: '1D↔3D 瞬态单边耦合（时间步进单块）' },
  { key: 'coupledMulti', bin: 'chflow-coupled-1d3d-multi', template: 'coupled1d3dMulti', label: '1D↔3D 稳态多边耦合（多耦合边同台）' },
  { key: 'coupledTransientMulti', bin: 'chflow-coupled-1d3d-transient-multi', template: 'transientCoupledMulti1d3d', label: '1D↔3D 瞬态多边耦合（逐边惰性/形状项开关）' },
];

const COUPLED_BY_TEMPLATE = new Map(
  COUPLED_FAMILY.map((e) => [e.template, e.key]),
);

export const TEMPLATE_IDS = [
  'steadyNetwork',
  'steadyEquipmentValve',
  'steadyEquipmentPump',
  'steadyNetworkMultiphase',
  'transientBlowdown',
  'twoFluidTerrainSlug',
  'coupled1d3d',
  // coupling family templates beyond the pre-existing steady single-edge case
  ...COUPLED_FAMILY.filter((e) => e.key !== 'coupled').map((e) => e.template),
  'nodalVogel',
  'pvtFlash',
  'startedChannel',
  // E1 (§5.181): 3D family templates (one per wired 3D app)
  ...THREE_D_FAMILY.filter((e) => e.key !== 'threeD').map((e) => e.template),
  // §5.281 family (batches 17/17b/18): the choke / API choke / multiphase
  // pump point elements, each backed by its CTest-verified case dict.
  'twoPhaseChokes',
  'apiChokes',
  'multiphasePumpMap',
];

/** Which tab a template opens into and how it feeds the workspace. */
export function templateTarget(id) {
  if (id === 'twoFluidTerrainSlug') return { tab: 'slug', kind: 'slug' };
  if (COUPLED_BY_TEMPLATE.has(id)) return { tab: 'coupled', kind: 'coupled', engine: COUPLED_BY_TEMPLATE.get(id) };
  if (id === 'nodalVogel') return { tab: 'nodal', kind: 'nodal' };
  if (id === 'pvtFlash') return { tab: 'pvt', kind: 'pvt' };
  if (THREE_D_BY_TEMPLATE.has(id)) return { tab: 'dict', kind: '3d', engine: THREE_D_BY_TEMPLATE.get(id) };
  if (id === 'transientBlowdown') return { tab: 'canvas', kind: 'dict' };
  return { tab: 'canvas', kind: 'dict' };
}

/** Steady dictionary templates can be batch-run against the current model. */
export function isSteadyComparable(id) {
  return /^steady/.test(id);
}

/**
 * Templates whose dictionaries carry blocks the drag-editor model cannot
 * round-trip (blackoil / PVT compositional). Loading one still runs and
 * renders exactly (the raw dict is the run authority), but model-fidelity
 * features — the drag editor and the parameter sweep — are disabled for it
 * and the UI says so, instead of silently dropping physics.
 */
export const PARTIAL_FIDELITY_IDS = [
  'steadyNetworkMultiphase',
  // §5.301f: tank nodes (volume/bulkModulus/liquidFraction) and the two-fluid
  // sealed V-chain (no nodes block at all) cannot round-trip through the
  // drag-editor model — the raw dict stays the run authority, the editor says so.
  'transientBlowdown',
  'twoFluidTerrainSlug',
  // §5.281 family: pure point-element blocks (chokes / apiChokes /
  // twoPhaseChokes / multiphasePumpMaps) with no nodes/pipes to round-trip;
  // the raw dict is the run authority, the drag editor and sweep stay off.
  'twoPhaseChokes',
  'apiChokes',
  'multiphasePumpMap',
];

export function isPartialFidelity(id) {
  return PARTIAL_FIDELITY_IDS.includes(id);
}
