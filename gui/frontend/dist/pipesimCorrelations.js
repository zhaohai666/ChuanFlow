// PIPESIM 相关式目录（GUI 显示/校验层）。
// 数据来源：厂商模型的三张平行相关式表（流型图 / 持液率 / 组合词）。
//
// 关键结构：PIPESIM 把「流型图」和「持液率相关式」设计成**正交**的两层
// （BBOTD = Beggs-Brill Original + Taitel-Dukler 图）；ChuanFlow kernel 现在
// 也有独立的 flowPatternMap 轴，与 correlation 和 flowPattern 可组合。
// 已实现 BB/TD/DR/ORK/EATON/MB/GA 七张图；其余厂商图名仍是合法词但无独立实现。
// exact=true 只表示家族对应，不表示图/变体也逐位一致。

const DATA = {
  "cfCorrelations": [
    "beggsBrill",
    "hagedornBrown",
    "dunsRos",
    "olgasSteady",
    "mukherjeeBrill",
    "lockhartMartinelli",
    "orkiszewski",
    "gray",
    "ansari",
    "zhangEtAl",
    "taitelDukler",
    "govierAziz",
    "oliemans",
    "baxendellThompson",
    "duklerKagan",
    "fanBrill",
    "shippen",
    "salama",
    "eaton",
    "noslip",
    "griffithWallis",
    "tuffpSteady",
    "xiao",
    "dukler"
  ],
  "pipesim": [
    {
      "code": "ANSARI",
      "map": "NONE",
      "variant": "BeggsBrillRe",
      "cf": "ansari",
      "exact": true,
      "cfIndex": 8
    },
    {
      "code": "BAXTHO",
      "map": "NONE",
      "variant": "vised",
      "cf": "baxendellThompson",
      "exact": true,
      "cfIndex": 13
    },
    {
      "code": "BBO",
      "map": "BB",
      "variant": null,
      "cf": "beggsBrill",
      "exact": false,
      "cfIndex": 0
    },
    {
      "code": "BBOTD",
      "map": "TD",
      "variant": null,
      "cf": "beggsBrill",
      "exact": false,
      "cfIndex": 0
    },
    {
      "code": "BBR",
      "map": "BB",
      "variant": null,
      "cf": "beggsBrill",
      "exact": true,
      "cfIndex": 0
    },
    {
      "code": "BBRTD",
      "map": "TD",
      "variant": "BeggsBrillOr",
      "cf": "beggsBrill",
      "exact": false,
      "cfIndex": 0
    },
    {
      "code": "BJA",
      "map": "TD",
      "variant": "iginal",
      "cf": null,
      "exact": false,
      "cfIndex": null
    },
    {
      "code": "DKAGAD",
      "map": "TD",
      "variant": null,
      "cf": "dukler",
      "exact": false,
      "cfIndex": 23
    },
    {
      "code": "DKAGAF",
      "map": "TD",
      "variant": null,
      "cf": "dukler",
      "exact": false,
      "cfIndex": 23
    },
    {
      "code": "DR",
      "map": "DR",
      "variant": null,
      "cf": "dunsRos",
      "exact": true,
      "cfIndex": 2
    },
    {
      "code": "DRTD",
      "map": "TD",
      "variant": "DunnsRos",
      "cf": "dunsRos",
      "exact": false,
      "cfIndex": 2
    },
    {
      "code": "FANBR",
      "map": "NONE",
      "variant": null,
      "cf": "fanBrill",
      "exact": true,
      "cfIndex": 15
    },
    {
      "code": "GA",
      "map": "GA",
      "variant": null,
      "cf": "govierAziz",
      "exact": true,
      "cfIndex": 11
    },
    {
      "code": "GRAY",
      "map": "DR",
      "variant": null,
      "cf": "gray",
      "exact": false,
      "cfIndex": 7
    },
    {
      "code": "GRAYM",
      "map": "DR",
      "variant": null,
      "cf": "gray",
      "exact": true,
      "cfIndex": 7
    },
    {
      "code": "GRAYO",
      "map": "DR",
      "variant": "GoverAziz",
      "cf": "gray",
      "exact": false,
      "cfIndex": 7
    },
    {
      "code": "HBR",
      "map": "ORK",
      "variant": null,
      "cf": "hagedornBrown",
      "exact": true,
      "cfIndex": 1
    },
    {
      "code": "HBO",
      "map": "ORK",
      "variant": null,
      "cf": "hagedornBrown",
      "exact": true,
      "cfIndex": 1
    },
    {
      "code": "HBRDR",
      "map": "DR",
      "variant": null,
      "cf": "hagedornBrown",
      "exact": false,
      "cfIndex": 1
    },
    {
      "code": "LOCKMAR",
      "map": "LOCKMAR",
      "variant": null,
      "cf": "lockhartMartinelli",
      "exact": true,
      "cfIndex": 5
    },
    {
      "code": "LOCKMARTD",
      "map": "TD",
      "variant": "GrayModified",
      "cf": "lockhartMartinelli",
      "exact": false,
      "cfIndex": 5
    },
    {
      "code": "MB",
      "map": "MB",
      "variant": null,
      "cf": "mukherjeeBrill",
      "exact": true,
      "cfIndex": 4
    },
    {
      "code": "NOSLIP",
      "map": "NOSLIP",
      "variant": null,
      "cf": "noslip",
      "exact": true,
      "cfIndex": 19
    },
    {
      "code": "OLGAS11",
      "map": "OLGAS11",
      "variant": null,
      "cf": "olgasSteady",
      "exact": false,
      "cfIndex": 3
    },
    {
      "code": "OLGAS10",
      "map": "OLGAS10",
      "variant": null,
      "cf": null,
      "exact": false,
      "cfIndex": null
    },
    {
      "code": "OLIEMANS",
      "map": "TD",
      "variant": "GrayOriginal",
      "cf": "oliemans",
      "exact": true,
      "cfIndex": 12
    },
    {
      "code": "ORK",
      "map": "ORK",
      "variant": null,
      "cf": "orkiszewski",
      "exact": true,
      "cfIndex": 6
    },
    {
      "code": "POTCAR",
      "map": "NONE",
      "variant": null,
      "cf": null,
      "exact": false,
      "cfIndex": null
    },
    {
      "code": "TBB",
      "map": "NONE",
      "variant": null,
      "cf": "beggsBrill",
      "exact": false,
      "cfIndex": 0
    },
    {
      "code": "TDR",
      "map": "NONE",
      "variant": null,
      "cf": "dunsRos",
      "exact": false,
      "cfIndex": 2
    },
    {
      "code": "TDUK",
      "map": "NONE",
      "variant": "HagedornBrow",
      "cf": null,
      "exact": false,
      "cfIndex": null
    },
    {
      "code": "TGA",
      "map": "NONE",
      "variant": "nRevised",
      "cf": "govierAziz",
      "exact": false,
      "cfIndex": 11
    },
    {
      "code": "THB",
      "map": "NONE",
      "variant": null,
      "cf": "hagedornBrown",
      "exact": false,
      "cfIndex": 1
    },
    {
      "code": "THBO",
      "map": "NONE",
      "variant": null,
      "cf": "hagedornBrown",
      "exact": false,
      "cfIndex": 1
    },
    {
      "code": "THBR",
      "map": "NONE",
      "variant": null,
      "cf": "hagedornBrown",
      "exact": false,
      "cfIndex": 1
    },
    {
      "code": "TMB",
      "map": "NONE",
      "variant": "HagedornBrow",
      "cf": "mukherjeeBrill",
      "exact": false,
      "cfIndex": 4
    },
    {
      "code": "TORK",
      "map": "NONE",
      "variant": "nOriginal",
      "cf": "orkiszewski",
      "exact": false,
      "cfIndex": 6
    },
    {
      "code": "XIAO",
      "map": "NONE",
      "variant": null,
      "cf": "xiao",
      "exact": true,
      "cfIndex": 22
    },
    {
      "code": "ZHANG",
      "map": "NONE",
      "variant": null,
      "cf": "zhangEtAl",
      "exact": true,
      "cfIndex": 9
    }
  ],
  "displayToCode": {
    "BeggsBrillRevised": "BBR",
    "BeggsBrillOriginal": "BBO",
    "DunnsRos": "DR",
    "GoverAziz": "GA",
    "GrayModified": "GRAYM",
    "GrayOriginal": "GRAYO",
    "HagedornBrownRevised": "HBR",
    "HagedornBrownOriginal": "HBO",
    "MukherjeeBrill": "MB",
    "Olga": "OLGAS11",
    "Orkiszewski": "ORK"
  },
  "flowPatternMaps": [
    "DR",
    "TD",
    "BB",
    "GA",
    "ORK",
    "NOSLIP",
    "LOCKMAR",
    "MB",
    "DUKLER",
    "NONE"
  ],
  "implementedFlowPatternMaps": [
    "BB",
    "TD",
    "DR",
    "ORK",
    "EATON",
    "MB",
    "GA"
  ]
};

export const CF_CORRELATIONS = DATA.cfCorrelations;
export const PIPESIM_CORRELATIONS = DATA.pipesim;
export const PIPESIM_DISPLAY_TO_CODE = DATA.displayToCode;
export const FLOW_PATTERN_MAPS = DATA.flowPatternMaps;
/** 内核已实现的独立流型图轴（其余厂商图名仍是合法输入，但无实现）。 */
export const IMPLEMENTED_FLOW_PATTERN_MAPS = DATA.implementedFlowPatternMaps;

/** PIPESIM 代码 -> ChuanFlow 家族名；无对应物返回 null。 */
export function pipesimToCf(code) {
  const k = String(code || '').toUpperCase();
  return PIPESIM_CORRELATIONS.find((r) => r.code === k) || null;
}

/** ChuanFlow 家族名 -> 能落到它的 PIPESIM 代码列表。 */
export function cfToPipesim(cf) {
  return PIPESIM_CORRELATIONS.filter((r) => r.cf === cf).map((r) => r.code);
}

/** 有家族对应（无论 exact）的条数 / 完全没有对应物的代码。 */
export function alignment() {
  const total = PIPESIM_CORRELATIONS.length;
  const mapped = PIPESIM_CORRELATIONS.filter((r) => r.cf !== null);
  const exact = mapped.filter((r) => r.exact);
  return {
    total,
    mapped: mapped.length,
    exact: exact.length,
    coverage: mapped.length / total,
    exactCoverage: exact.length / total,
    unmapped: PIPESIM_CORRELATIONS.filter((r) => r.cf === null).map((r) => r.code),
    cfCount: CF_CORRELATIONS.length,
  };
}

/** 这个 PIPESIM 代码是否需要一条独立的「流型图」轴（现在可以接线）。 */
export function needsOrthogonalMap(code) {
  const r = pipesimToCf(code);
  if (!r || !r.map || r.map === 'NONE') return false;
  // 家族自带图（BBR/BBO 的 BB）不算；显式 TD 或换家族的图才算。
  return r.cf !== null && r.map !== (r.cf === 'beggsBrill' ? 'BB' : null);
}

/** 这条组合所需的流型图是否已在内核实现为独立轴。 */
export function orthogonalMapSupported(code) {
  const r = pipesimToCf(code);
  return !!r && IMPLEMENTED_FLOW_PATTERN_MAPS.includes(r.map);
}

export function selfCheck() {
  const errs = [];
  if (PIPESIM_CORRELATIONS.length !== 39) errs.push('PIPESIM 相关式不是 39 条');
  if (FLOW_PATTERN_MAPS.length !== 10) errs.push('流型图不是 10 个');
  if (CF_CORRELATIONS.length !== 24) errs.push('内核相关式不是 24 个');
  for (const r of PIPESIM_CORRELATIONS) {
    if (r.cf !== null && !CF_CORRELATIONS.includes(r.cf)) errs.push(`${r.code} -> 未知 ${r.cf}`);
  }
  return errs;
}
