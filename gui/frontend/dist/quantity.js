/**
 * OLGA 量纲/单位换算引擎（GUI 显示层）。
 *
 * 数据来源：OLGA 厂商量纲/单位目录（92 个量纲、371 个单位），
 * factor/offset 保留厂商给定的十进制位数，**不做二次舍入、不补全**。
 *
 * 约定（与案例字典的关系）：
 *   - 案例字典永远是 SI（README「字典即 SI」惯例），本模块只做**显示层**换算；
 *   - 换算与 OLGA 同构：value_base = value_u * factor + offset，
 *     即 factor/offset 的定义方向是「该单位 → 该量纲的基准单位」
 *     （F→C 的 factor 0.5555…/offset −17.777… 就是 (F−32)·5/9 的展开式，
 *     K→C 的 offset −273.15 同理）。因此 offset 的单位是基准单位、不是源单位。
 *   - 量纲名里的 `/`、`-` 是**字面量**（`MASS/TIME`、`THERMAL_CONDUCTIVITY`
 *     的基准 `W/m-C` 都是独立量纲 ID 的一部分），不是可约分的算式。
 *
 * 纯函数：无 DOM、无 Tauri，`node --test` 覆盖往返、厂商常数复现与缺省回退。
 */

/** 量纲表：name -> {baseUnit, units:[{name,factor,offset}]} */
export const QUANTITIES = {
  "1/ANGULAR_VELOCITY": {
    "baseUnit": "1/rpm",
    "units": [
      {"name": "1/rpm", "factor": 1.0, "offset": 0.0},
      {"name": "d", "factor": 1440.0, "offset": 0.0},
      {"name": "h", "factor": 60.0, "offset": 0.0},
      {"name": "M", "factor": 1.0, "offset": 0.0},
      {"name": "s", "factor": 0.0166666666666667, "offset": 0.0}
    ]
  },
  "1/FLOWRATE": {
    "baseUnit": "1/m3/s",
    "units": [
      {"name": "1/bbl/d", "factor": 543440.658670206, "offset": 0.0},
      {"name": "1/bbl/M", "factor": 377.389346298754, "offset": 0.0},
      {"name": "1/ft3/d", "factor": 3051187.20473662, "offset": 0.0},
      {"name": "1/ft3/h", "factor": 127132.800197359, "offset": 0.0},
      {"name": "1/ft3/s", "factor": 35.3146667214886, "offset": 0.0},
      {"name": "1/m3/d", "factor": 86400.0, "offset": 0.0},
      {"name": "1/m3/h", "factor": 3600.0, "offset": 0.0},
      {"name": "1/m3/s", "factor": 1.0, "offset": 0.0}
    ]
  },
  "1/LENGTH": {
    "baseUnit": "1/m",
    "units": [
      {"name": "1/cm", "factor": 100.0, "offset": 0.0},
      {"name": "1/ft", "factor": 3.28083989501312, "offset": 0.0},
      {"name": "1/km", "factor": 0.001, "offset": 0.0},
      {"name": "1/m", "factor": 1.0, "offset": 0.0},
      {"name": "1/miles", "factor": 0.000621371192237334, "offset": 0.0},
      {"name": "1/mm", "factor": 1000.0, "offset": 0.0}
    ]
  },
  "1/PRESSURE_DIFFERENCE": {
    "baseUnit": "1/Pa",
    "units": [
      {"name": "1/atm", "factor": 9.86923266716013e-06, "offset": 0.0},
      {"name": "1/bar", "factor": 1e-05, "offset": 0.0},
      {"name": "1/kgf/cm2", "factor": 1.01971621297793e-05, "offset": 0.0},
      {"name": "1/KP/cm2", "factor": 1.01971621297793e-05, "offset": 0.0},
      {"name": "1/kPa", "factor": 0.001, "offset": 0.0},
      {"name": "1/Pa", "factor": 1.0, "offset": 0.0},
      {"name": "1/psi", "factor": 0.000145037725185479, "offset": 0.0}
    ]
  },
  "1/STDFLOWRATE": {
    "baseUnit": "1/Sm3/s",
    "units": [
      {"name": "1/MMscf/d", "factor": 3.05118720473662, "offset": 0.0},
      {"name": "1/MSm3/d", "factor": 0.0864, "offset": 0.0},
      {"name": "1/MSm3/s", "factor": 1e-06, "offset": 0.0},
      {"name": "1/scf/d", "factor": 3051187.20473662, "offset": 0.0},
      {"name": "1/scf/s", "factor": 35.3146667214886, "offset": 0.0},
      {"name": "1/Sm3/d", "factor": 86400.0, "offset": 0.0},
      {"name": "1/Sm3/s", "factor": 1.0, "offset": 0.0}
    ]
  },
  "ACCELERATION": {
    "baseUnit": "m/s2",
    "units": [
      {"name": "cm/s2", "factor": 0.01, "offset": 0.0},
      {"name": "ft/s2", "factor": 0.3048, "offset": 0.0},
      {"name": "in/s2", "factor": 0.0254, "offset": 0.0},
      {"name": "m/s2", "factor": 1.0, "offset": 0.0}
    ]
  },
  "ANGLE": {
    "baseUnit": "degree",
    "units": [
      {"name": "deg", "factor": 1.0, "offset": 0.0},
      {"name": "degree", "factor": 1.0, "offset": 0.0},
      {"name": "rad", "factor": 57.2957795130823, "offset": 0.0}
    ]
  },
  "ANGULAR_ACCELERATION": {
    "baseUnit": "rad/s2",
    "units": [
      {"name": "R/s2", "factor": 6.28318530717959, "offset": 0.0},
      {"name": "rad/s2", "factor": 1.0, "offset": 0.0},
      {"name": "rpm/M", "factor": 0.00174532925199433, "offset": 0.0},
      {"name": "rpm/s", "factor": 0.10471975511966, "offset": 0.0}
    ]
  },
  "ANGULAR_VELOCITY": {
    "baseUnit": "rpm",
    "units": [
      {"name": "1/s", "factor": 60.0, "offset": 0.0},
      {"name": "rad/s", "factor": 9.54929658551372, "offset": 0.0},
      {"name": "rpm", "factor": 1.0, "offset": 0.0}
    ]
  },
  "AREA": {
    "baseUnit": "m2",
    "units": [
      {"name": "cm2", "factor": 0.0001, "offset": 0.0},
      {"name": "ft2", "factor": 0.09290304, "offset": 0.0},
      {"name": "in2", "factor": 0.00064516, "offset": 0.0},
      {"name": "m2", "factor": 1.0, "offset": 0.0}
    ]
  },
  "CGR": {
    "baseUnit": "Sm3/Sm3",
    "units": [
      {"name": "m3/m3", "factor": 1.0, "offset": 0.0},
      {"name": "scf/scf", "factor": 1.0, "offset": 0.0},
      {"name": "Sm3/Sm3", "factor": 1.0, "offset": 0.0},
      {"name": "stb/mmscf", "factor": 5.61457291804931e-06, "offset": 0.0},
      {"name": "stb/scf", "factor": 5.61457291804931, "offset": 0.0}
    ]
  },
  "CORROSION_RATE": {
    "baseUnit": "mm/y",
    "units": [
      {"name": "mm/y", "factor": 1.0, "offset": 0.0}
    ]
  },
  "DENSITY": {
    "baseUnit": "kg/m3",
    "units": [
      {"name": "g/cm3", "factor": 1000.0, "offset": 0.0},
      {"name": "kg/m3", "factor": 1.0, "offset": 0.0},
      {"name": "lb/ft3", "factor": 16.0184633739601, "offset": 0.0},
      {"name": "lb/in3", "factor": 27679.9047102031, "offset": 0.0}
    ]
  },
  "DENSITY/PRESSURE": {
    "baseUnit": "kg/m-N",
    "units": [
      {"name": "kg/m-N", "factor": 1.0, "offset": 0.0},
      {"name": "s2/m2", "factor": 1.0, "offset": 0.0}
    ]
  },
  "DENSITY/TEMPERATURE": {
    "baseUnit": "kg/m3-K",
    "units": [
      {"name": "kg/m3-C", "factor": 1.0, "offset": 0.0},
      {"name": "kg/m3-K", "factor": 1.0, "offset": 0.0}
    ]
  },
  "DENSITY/TIME": {
    "baseUnit": "kg/m3-s",
    "units": [
      {"name": "kg/m3-s", "factor": 1.0, "offset": 0.0}
    ]
  },
  "DIFFUSION_COEFFICIENT": {
    "baseUnit": "m2/s",
    "units": [
      {"name": "cm2/s", "factor": 0.0001, "offset": 0.0},
      {"name": "m2/s", "factor": 1.0, "offset": 0.0}
    ]
  },
  "DYNAMIC_VISCOSITY": {
    "baseUnit": "N-s/m2",
    "units": [
      {"name": "CP", "factor": 0.001, "offset": 0.0},
      {"name": "kg/m-h", "factor": 0.000277777777777778, "offset": 0.0},
      {"name": "lb/ft-h", "factor": 0.000413378873213765, "offset": 0.0},
      {"name": "N-s/m2", "factor": 1.0, "offset": 0.0}
    ]
  },
  "ENTHALPY": {
    "baseUnit": "J",
    "units": [
      {"name": "Btu", "factor": 1055.05585262, "offset": 0.0},
      {"name": "cal", "factor": 4.1868, "offset": 0.0},
      {"name": "J", "factor": 1.0, "offset": 0.0}
    ]
  },
  "ENTHALPY/MASS": {
    "baseUnit": "J/kg",
    "units": [
      {"name": "Btu/lb", "factor": 2326.0, "offset": 0.0},
      {"name": "cal/kg", "factor": 4.1868, "offset": 0.0},
      {"name": "J/kg", "factor": 1.0, "offset": 0.0}
    ]
  },
  "ENTHALPY/MOL": {
    "baseUnit": "J/mol",
    "units": [
      {"name": "Btu/lbmol", "factor": 2.326, "offset": 0.0},
      {"name": "cal/mol", "factor": 4.1868, "offset": 0.0},
      {"name": "J/mol", "factor": 1.0, "offset": 0.0}
    ]
  },
  "ENTHALPY/MOL-TEMP": {
    "baseUnit": "J/mol-K",
    "units": [
      {"name": "Btu/lbmol-R", "factor": 4.1868, "offset": 0.0},
      {"name": "J/mol-K", "factor": 1.0, "offset": 0.0}
    ]
  },
  "ENTHALPY/VOLUME": {
    "baseUnit": "J/m3",
    "units": [
      {"name": "Btu/ft3", "factor": 37258.9458078313, "offset": 0.0},
      {"name": "cal/m3", "factor": 4.1868, "offset": 0.0},
      {"name": "J/m3", "factor": 1.0, "offset": 0.0}
    ]
  },
  "ENTROPY": {
    "baseUnit": "J/K",
    "units": [
      {"name": "Btu/R", "factor": 1899.100534716, "offset": 0.0},
      {"name": "cal/K", "factor": 4.1868, "offset": 0.0},
      {"name": "J/K", "factor": 1.0, "offset": 0.0}
    ]
  },
  "ENTROPY/MASS": {
    "baseUnit": "J/kg-K",
    "units": [
      {"name": "Btu/lb-R", "factor": 4186.8, "offset": 0.0},
      {"name": "cal/kg-K", "factor": 4.1868, "offset": 0.0},
      {"name": "J/kg-C", "factor": 1.0, "offset": 0.0},
      {"name": "J/kg-K", "factor": 1.0, "offset": 0.0}
    ]
  },
  "ENTROPY/MOL": {
    "baseUnit": "J/mol-K",
    "units": [
      {"name": "Btu/lbmol-R", "factor": 4.1868, "offset": 0.0},
      {"name": "cal/mol-K", "factor": 4.1868, "offset": 0.0},
      {"name": "J/mol-K", "factor": 1.0, "offset": 0.0}
    ]
  },
  "ENTROPY/VOLUME": {
    "baseUnit": "J/m3-K",
    "units": [
      {"name": "Btu/ft3-R", "factor": 37258.9458078313, "offset": 0.0},
      {"name": "cal/m3-K", "factor": 4.1868, "offset": 0.0},
      {"name": "J/m3-K", "factor": 1.0, "offset": 0.0}
    ]
  },
  "FORCE": {
    "baseUnit": "N",
    "units": [
      {"name": "dyn", "factor": 1e-05, "offset": 0.0},
      {"name": "kgf", "factor": 9.80665, "offset": 0.0},
      {"name": "lbf", "factor": 4.448222, "offset": 0.0},
      {"name": "N", "factor": 1.0, "offset": 0.0}
    ]
  },
  "FRACTION": {
    "baseUnit": "-",
    "units": [
      {"name": "%", "factor": 0.01, "offset": 0.0},
      {"name": "-", "factor": 1.0, "offset": 0.0}
    ]
  },
  "FREQUENCY": {
    "baseUnit": "1/s",
    "units": [
      {"name": "1/h", "factor": 0.000277777777777778, "offset": 0.0},
      {"name": "1/M", "factor": 0.0166666666666667, "offset": 0.0},
      {"name": "1/s", "factor": 1.0, "offset": 0.0},
      {"name": "Hz", "factor": 1.0, "offset": 0.0}
    ]
  },
  "FRICTION_FACTOR": {
    "baseUnit": "Ns/m",
    "units": [
      {"name": "Ns/m", "factor": 1.0, "offset": 0.0}
    ]
  },
  "GAS_STDFLOWRATE": {
    "baseUnit": "Sm3/s",
    "units": [
      {"name": "MMscf/d", "factor": 0.32774128, "offset": 0.0},
      {"name": "Mscf/d", "factor": 0.00032774128, "offset": 0.0},
      {"name": "MSm3/d", "factor": 11.5740740740741, "offset": 0.0},
      {"name": "scf/d", "factor": 3.2774128e-07, "offset": 0.0},
      {"name": "scf/h", "factor": 7.86579072e-06, "offset": 0.0},
      {"name": "scf/s", "factor": 0.028316846592, "offset": 0.0},
      {"name": "Sm3/d", "factor": 1.15740740740741e-05, "offset": 0.0},
      {"name": "Sm3/h", "factor": 0.000277777777777778, "offset": 0.0},
      {"name": "Sm3/s", "factor": 1.0, "offset": 0.0},
      {"name": "STB/d", "factor": 1.84012731481481e-06, "offset": 0.0},
      {"name": "STB/M", "factor": 0.00264978333333333, "offset": 0.0}
    ]
  },
  "GAS_VOLUME": {
    "baseUnit": "m3",
    "units": [
      {"name": "bbl", "factor": 0.158987, "offset": 0.0},
      {"name": "cm3", "factor": 1e-06, "offset": 0.0},
      {"name": "ft3", "factor": 0.028316846592, "offset": 0.0},
      {"name": "L", "factor": 0.001, "offset": 0.0},
      {"name": "m3", "factor": 1.0, "offset": 0.0},
      {"name": "USgal", "factor": 0.003786, "offset": 0.0}
    ]
  },
  "GAS_VOLUME/TIME": {
    "baseUnit": "m3/s",
    "units": [
      {"name": "bbl/d", "factor": 1.84012731481481e-06, "offset": 0.0},
      {"name": "bbl/m", "factor": 0.00264978333333333, "offset": 0.0},
      {"name": "ft3/d", "factor": 3.2774128e-07, "offset": 0.0},
      {"name": "ft3/h", "factor": 7.86579072e-06, "offset": 0.0},
      {"name": "ft3/s", "factor": 0.028316846592, "offset": 0.0},
      {"name": "m3/d", "factor": 1.15740740740741e-05, "offset": 0.0},
      {"name": "m3/h", "factor": 0.000277777777777778, "offset": 0.0},
      {"name": "m3/s", "factor": 1.0, "offset": 0.0}
    ]
  },
  "GOR": {
    "baseUnit": "Sm3/Sm3",
    "units": [
      {"name": "m3/m3", "factor": 1.0, "offset": 0.0},
      {"name": "mmscf/stb", "factor": 178107.937076616, "offset": 0.0},
      {"name": "scf/scf", "factor": 1.0, "offset": 0.0},
      {"name": "scf/STB", "factor": 0.178107937076616, "offset": 0.0},
      {"name": "Sm3/Sm3", "factor": 1.0, "offset": 0.0}
    ]
  },
  "HEAT_TRANS./LENGTH": {
    "baseUnit": "W/m",
    "units": [
      {"name": "Btu/s-ft", "factor": 3461.46933274278, "offset": 0.0},
      {"name": "kW/m", "factor": 1000.0, "offset": 0.0},
      {"name": "W/m", "factor": 1.0, "offset": 0.0}
    ]
  },
  "HEATFLUX": {
    "baseUnit": "W/m2",
    "units": [
      {"name": "Btu/ft2-s", "factor": 11356.526682227, "offset": 0.0},
      {"name": "Btu/in2-s", "factor": 1635339.84224068, "offset": 0.0},
      {"name": "kW/m2", "factor": 1000.0, "offset": 0.0},
      {"name": "W/cm2", "factor": 10000.0, "offset": 0.0},
      {"name": "W/m2", "factor": 1.0, "offset": 0.0}
    ]
  },
  "KINEMATIC_VISCOSITY": {
    "baseUnit": "m2/s",
    "units": [
      {"name": "CST", "factor": 1e-06, "offset": 0.0},
      {"name": "ft2/hr", "factor": 2.5806e-05, "offset": 0.0},
      {"name": "in2/s", "factor": 0.00064516, "offset": 0.0},
      {"name": "m2/s", "factor": 1.0, "offset": 0.0}
    ]
  },
  "LENGTH": {
    "baseUnit": "m",
    "units": [
      {"name": "cm", "factor": 0.01, "offset": 0.0},
      {"name": "ft", "factor": 0.3048, "offset": 0.0},
      {"name": "in", "factor": 0.0254, "offset": 0.0},
      {"name": "km", "factor": 1000.0, "offset": 0.0},
      {"name": "m", "factor": 1.0, "offset": 0.0},
      {"name": "MILES", "factor": 1609.344, "offset": 0.0},
      {"name": "mm", "factor": 0.001, "offset": 0.0}
    ]
  },
  "LIQ_STDFLOWRATE": {
    "baseUnit": "Sm3/s",
    "units": [
      {"name": "MMscf/d", "factor": 0.32774128, "offset": 0.0},
      {"name": "Mscf/d", "factor": 0.00032774128, "offset": 0.0},
      {"name": "MSm3/d", "factor": 11.5740740740741, "offset": 0.0},
      {"name": "scf/d", "factor": 3.2774128e-07, "offset": 0.0},
      {"name": "scf/h", "factor": 7.86579072e-06, "offset": 0.0},
      {"name": "scf/s", "factor": 0.028316846592, "offset": 0.0},
      {"name": "Sm3/d", "factor": 1.15740740740741e-05, "offset": 0.0},
      {"name": "Sm3/h", "factor": 0.000277777777777778, "offset": 0.0},
      {"name": "Sm3/s", "factor": 1.0, "offset": 0.0},
      {"name": "STB/d", "factor": 1.84012731481481e-06, "offset": 0.0},
      {"name": "STB/M", "factor": 0.00264978333333333, "offset": 0.0}
    ]
  },
  "LIQ_VOLUME": {
    "baseUnit": "m3",
    "units": [
      {"name": "bbl", "factor": 0.158987, "offset": 0.0},
      {"name": "cm3", "factor": 1e-06, "offset": 0.0},
      {"name": "ft3", "factor": 0.028316846592, "offset": 0.0},
      {"name": "L", "factor": 0.001, "offset": 0.0},
      {"name": "m3", "factor": 1.0, "offset": 0.0},
      {"name": "USgal", "factor": 0.003786, "offset": 0.0}
    ]
  },
  "LIQ_VOLUME/TIME": {
    "baseUnit": "m3/s",
    "units": [
      {"name": "bbl/d", "factor": 1.84012731481481e-06, "offset": 0.0},
      {"name": "bbl/m", "factor": 0.00264978333333333, "offset": 0.0},
      {"name": "ft3/d", "factor": 3.2774128e-07, "offset": 0.0},
      {"name": "ft3/h", "factor": 7.86579072e-06, "offset": 0.0},
      {"name": "ft3/s", "factor": 0.028316846592, "offset": 0.0},
      {"name": "m3/d", "factor": 1.15740740740741e-05, "offset": 0.0},
      {"name": "m3/h", "factor": 0.000277777777777778, "offset": 0.0},
      {"name": "m3/s", "factor": 1.0, "offset": 0.0}
    ]
  },
  "LOGARITHMIC_FRICTION_FACTOR": {
    "baseUnit": "N/m2",
    "units": [
      {"name": "N/m2", "factor": 1.0, "offset": 0.0}
    ]
  },
  "MASS": {
    "baseUnit": "kg",
    "units": [
      {"name": "g", "factor": 0.001, "offset": 0.0},
      {"name": "kg", "factor": 1.0, "offset": 0.0},
      {"name": "lb", "factor": 0.45359237, "offset": 0.0},
      {"name": "oz", "factor": 0.0283495231, "offset": 0.0},
      {"name": "t", "factor": 1000.0, "offset": 0.0}
    ]
  },
  "MASS/AREA": {
    "baseUnit": "kg/m2",
    "units": [
      {"name": "g/cm2", "factor": 10.0, "offset": 0.0},
      {"name": "g/ft2", "factor": 0.0107639104167097, "offset": 0.0},
      {"name": "g/in2", "factor": 1.5500031000062, "offset": 0.0},
      {"name": "g/m2", "factor": 0.001, "offset": 0.0},
      {"name": "kg/ft2", "factor": 10.7639104167097, "offset": 0.0},
      {"name": "kg/m2", "factor": 1.0, "offset": 0.0}
    ]
  },
  "MASS/LENGTH": {
    "baseUnit": "kg/m",
    "units": [
      {"name": "g/cm", "factor": 0.1, "offset": 0.0},
      {"name": "g/ft", "factor": 0.00328083989501312, "offset": 0.0},
      {"name": "g/in", "factor": 0.0393700787401575, "offset": 0.0},
      {"name": "g/m", "factor": 0.001, "offset": 0.0},
      {"name": "kg/m", "factor": 1.0, "offset": 0.0},
      {"name": "lb/ft", "factor": 1.48816394356955, "offset": 0.0},
      {"name": "lb/in", "factor": 17.8579673228346, "offset": 0.0}
    ]
  },
  "MASS/TIME": {
    "baseUnit": "kg/s",
    "units": [
      {"name": "kg/h", "factor": 0.000277777777777778, "offset": 0.0},
      {"name": "kg/s", "factor": 1.0, "offset": 0.0},
      {"name": "lb/h", "factor": 0.000125997880555556, "offset": 0.0},
      {"name": "lb/s", "factor": 0.45359237, "offset": 0.0}
    ]
  },
  "MASS/TIME-AREA": {
    "baseUnit": "kg/s-m2",
    "units": [
      {"name": "kg/h-m2", "factor": 0.000277777777777778, "offset": 0.0},
      {"name": "kg/s-cm2", "factor": 10000.0, "offset": 0.0},
      {"name": "kg/s-m2", "factor": 1.0, "offset": 0.0},
      {"name": "lb/h-m2", "factor": 0.000125997880555556, "offset": 0.0},
      {"name": "lb/s-m2", "factor": 0.45359237, "offset": 0.0}
    ]
  },
  "MASS/TIME-PRESSURE": {
    "baseUnit": "kg/s-Pa",
    "units": [
      {"name": "kg/s-Pa", "factor": 1.0, "offset": 0.0},
      {"name": "lb/s-psi", "factor": 6.57880055062899e-05, "offset": 0.0}
    ]
  },
  "MOL": {
    "baseUnit": "mol",
    "units": [
      {"name": "kmol", "factor": 1000.0, "offset": 0.0},
      {"name": "lbmol", "factor": 453.59237, "offset": 0.0},
      {"name": "mol", "factor": 1.0, "offset": 0.0}
    ]
  },
  "MOL/MASS": {
    "baseUnit": "mol/kg",
    "units": [
      {"name": "lbmol/lb", "factor": 1000.0, "offset": 0.0},
      {"name": "mol/g", "factor": 1000.0, "offset": 0.0},
      {"name": "mol/kg", "factor": 1.0, "offset": 0.0}
    ]
  },
  "MOL/VOLUME": {
    "baseUnit": "mol/m3",
    "units": [
      {"name": "lbmol/ft3", "factor": 16020.0, "offset": 0.0},
      {"name": "mol/cm3", "factor": 1000000.0, "offset": 0.0},
      {"name": "mol/L", "factor": 1000.0, "offset": 0.0},
      {"name": "mol/m3", "factor": 1.0, "offset": 0.0}
    ]
  },
  "MOLAR_RATE": {
    "baseUnit": "kmol/s",
    "units": [
      {"name": "kmol/s", "factor": 1.0, "offset": 0.0},
      {"name": "lbmol/s", "factor": 0.4536, "offset": 0.0},
      {"name": "mol/s", "factor": 0.001, "offset": 0.0}
    ]
  },
  "MOLCONC/METER": {
    "baseUnit": "mol/m4",
    "units": [
      {"name": "lbmol/ft4", "factor": 52550.0, "offset": 0.0},
      {"name": "mol/cm4", "factor": 100000000.0, "offset": 0.0},
      {"name": "mol/m4", "factor": 1.0, "offset": 0.0}
    ]
  },
  "MOLDEN/TEMPERATURE": {
    "baseUnit": "mol/m3-K",
    "units": [
      {"name": "mol/m3-K", "factor": 1.0, "offset": 0.0}
    ]
  },
  "MOLECULAR_WEIGHT": {
    "baseUnit": "kg/kmol",
    "units": [
      {"name": "g/mol", "factor": 1.0, "offset": 0.0},
      {"name": "kg/kmol", "factor": 1.0, "offset": 0.0},
      {"name": "kg/mol", "factor": 1000.0, "offset": 0.0},
      {"name": "lb/lbmol", "factor": 1.0, "offset": 0.0}
    ]
  },
  "PERMEABILITY": {
    "baseUnit": "mD",
    "units": [
      {"name": "D", "factor": 1000.0, "offset": 0.0},
      {"name": "mD", "factor": 1.0, "offset": 0.0}
    ]
  },
  "POWER": {
    "baseUnit": "W",
    "units": [
      {"name": "Btu/h", "factor": 0.293071070172222, "offset": 0.0},
      {"name": "hp", "factor": 745.69987158227, "offset": 0.0},
      {"name": "kW", "factor": 1000.0, "offset": 0.0},
      {"name": "W", "factor": 1.0, "offset": 0.0}
    ]
  },
  "POWER/LENGTH": {
    "baseUnit": "W/m",
    "units": [
      {"name": "Btu/h*m", "factor": 0.293071070172222, "offset": 0.0},
      {"name": "hp/m", "factor": 745.69987158227, "offset": 0.0},
      {"name": "kW/m", "factor": 1000.0, "offset": 0.0},
      {"name": "W/m", "factor": 1.0, "offset": 0.0}
    ]
  },
  "POWERS_OF_TEN": {
    "baseUnit": "k",
    "units": [
      {"name": "G", "factor": 1000000000.0, "offset": 0.0},
      {"name": "k", "factor": 1000.0, "offset": 0.0},
      {"name": "M", "factor": 1000000.0, "offset": 0.0},
      {"name": "T", "factor": 1000000000000.0, "offset": 0.0}
    ]
  },
  "PRESSURE": {
    "baseUnit": "Pa",
    "units": [
      {"name": "atm", "factor": 101325.0, "offset": 0.0},
      {"name": "bar", "factor": 100000.0, "offset": 0.0},
      {"name": "bara", "factor": 100000.0, "offset": 0.0},
      {"name": "barg", "factor": 100000.0, "offset": 101325.0},
      {"name": "kgf/cm2", "factor": 98066.5, "offset": 0.0},
      {"name": "KP/cm2", "factor": 98066.5, "offset": 0.0},
      {"name": "kPa", "factor": 1000.0, "offset": 0.0},
      {"name": "Pa", "factor": 1.0, "offset": 0.0},
      {"name": "psia", "factor": 6894.75788951578, "offset": 0.0},
      {"name": "psig", "factor": 6894.75788951578, "offset": 101325.0}
    ]
  },
  "PRESSURE-TIME/MASS": {
    "baseUnit": "Pa-s/kg",
    "units": [
      {"name": "Pa-s/kg", "factor": 1.0, "offset": 0.0},
      {"name": "psi-s/lb", "factor": 15200.3392153968, "offset": 0.0}
    ]
  },
  "PRESSURE/DISTANCE": {
    "baseUnit": "Pa/m",
    "units": [
      {"name": "Pa/m", "factor": 1.0, "offset": 0.0},
      {"name": "psi/ft", "factor": 22620.5967503799, "offset": 0.0}
    ]
  },
  "PRESSURE/TIME": {
    "baseUnit": "Pa/s",
    "units": [
      {"name": "atm/s", "factor": 101325.0, "offset": 0.0},
      {"name": "bar/s", "factor": 100000.0, "offset": 0.0},
      {"name": "kgf/cm2-M", "factor": 1634.44166666667, "offset": 0.0},
      {"name": "Pa/s", "factor": 1.0, "offset": 0.0},
      {"name": "psi/s", "factor": 6894.75788951578, "offset": 0.0}
    ]
  },
  "PRESSURE_DIFFERENCE": {
    "baseUnit": "Pa",
    "units": [
      {"name": "atm", "factor": 101325.0, "offset": 0.0},
      {"name": "bar", "factor": 100000.0, "offset": 0.0},
      {"name": "kgf/cm2", "factor": 98066.5, "offset": 0.0},
      {"name": "KP/cm2", "factor": 98066.5, "offset": 0.0},
      {"name": "kPa", "factor": 1000.0, "offset": 0.0},
      {"name": "Pa", "factor": 1.0, "offset": 0.0},
      {"name": "psi", "factor": 6894.75788951578, "offset": 0.0}
    ]
  },
  "QUADRATIC_FRICTION_FACTOR": {
    "baseUnit": "Ns2/m2",
    "units": [
      {"name": "Ns2/m2", "factor": 1.0, "offset": 0.0}
    ]
  },
  "RATE_PER_UNIT_TIME": {
    "baseUnit": "s",
    "units": [
      {"name": "d", "factor": 1.157e-05, "offset": 0.0},
      {"name": "h", "factor": 0.0002778, "offset": 0.0},
      {"name": "M", "factor": 0.01667, "offset": 0.0},
      {"name": "s", "factor": 1.0, "offset": 0.0}
    ]
  },
  "RELATIVE_DENSITY": {
    "baseUnit": "SPGR",
    "units": [
      {"name": "API", "factor": 131.5, "offset": 0.0},
      {"name": "SPGR", "factor": 1.0, "offset": 0.0}
    ]
  },
  "RESVOLUME/STDVOLUME": {
    "baseUnit": "Rm3/Sm3",
    "units": [
      {"name": "Rm3/Sm3", "factor": 1.0, "offset": 0.0}
    ]
  },
  "SPECIFIC_CAPACITY": {
    "baseUnit": "m3/R",
    "units": [
      {"name": "ft3/R", "factor": 0.028316846592, "offset": 0.0},
      {"name": "m3/R", "factor": 1.0, "offset": 0.0}
    ]
  },
  "SPECIFIC_HEAT": {
    "baseUnit": "J/kg-C",
    "units": [
      {"name": "Btu/lbm-F", "factor": 4186.8, "offset": 0.0},
      {"name": "Btu/lbm-R", "factor": 4186.8, "offset": 0.0},
      {"name": "J/kg-C", "factor": 1.0, "offset": 0.0},
      {"name": "J/kg-K", "factor": 1.0, "offset": 0.0}
    ]
  },
  "STANDARD_VOLUME": {
    "baseUnit": "Sm3",
    "units": [
      {"name": "MMscf", "factor": 28316.846592, "offset": 0.0},
      {"name": "Mscf", "factor": 28.316846592, "offset": 0.0},
      {"name": "Sbbl", "factor": 0.158987, "offset": 0.0},
      {"name": "SCF", "factor": 0.028316846592, "offset": 0.0},
      {"name": "Scm3", "factor": 1e-06, "offset": 0.0},
      {"name": "Sgal", "factor": 0.003786, "offset": 0.0},
      {"name": "SL", "factor": 0.001, "offset": 0.0},
      {"name": "Sm3", "factor": 1.0, "offset": 0.0}
    ]
  },
  "STATMASS_E0": {
    "baseUnit": "kg/m6",
    "units": [
      {"name": "kg/m6", "factor": 1.0, "offset": 0.0},
      {"name": "lb/ft6", "factor": 565.59, "offset": 0.0}
    ]
  },
  "STATMASS_E1": {
    "baseUnit": "kg/m5",
    "units": [
      {"name": "kg/m5", "factor": 1.0, "offset": 0.0},
      {"name": "lb/ft5", "factor": 172.47, "offset": 0.0}
    ]
  },
  "STATMASS_E2": {
    "baseUnit": "kg/m4",
    "units": [
      {"name": "kg/m4", "factor": 1.0, "offset": 0.0},
      {"name": "lb/ft4", "factor": 52.56, "offset": 0.0}
    ]
  },
  "STD_DENSITY": {
    "baseUnit": "kg/Sm3",
    "units": [
      {"name": "kg/Sm3", "factor": 1.0, "offset": 0.0}
    ]
  },
  "STDFLOWRATE/PRESSURE": {
    "baseUnit": "Sm3/s/Pa",
    "units": [
      {"name": "scf/d/psi", "factor": 4.7534849700577e-11, "offset": 0.0},
      {"name": "Sm3/d/bar", "factor": 1.15740740740741e-10, "offset": 0.0},
      {"name": "Sm3/s/Pa", "factor": 1.0, "offset": 0.0},
      {"name": "STB/d/psi", "factor": 2.66887879792404e-10, "offset": 0.0}
    ]
  },
  "SURFACE_TENSION": {
    "baseUnit": "N/m",
    "units": [
      {"name": "dyne/cm", "factor": 0.001, "offset": 0.0},
      {"name": "mN/m", "factor": 0.001, "offset": 0.0},
      {"name": "N/m", "factor": 1.0, "offset": 0.0}
    ]
  },
  "TEMPERATURE": {
    "baseUnit": "C",
    "units": [
      {"name": "C", "factor": 1.0, "offset": 0.0},
      {"name": "F", "factor": 0.555555555555556, "offset": -17.7777777777778},
      {"name": "K", "factor": 1.0, "offset": -273.15},
      {"name": "R", "factor": 0.555555555555556, "offset": -273.15}
    ]
  },
  "TEMPERATURE/TIME": {
    "baseUnit": "C/s",
    "units": [
      {"name": "C/s", "factor": 1.0, "offset": 0.0},
      {"name": "K/s", "factor": 1.0, "offset": 0.0},
      {"name": "R/s", "factor": 0.555555555555556, "offset": 0.0}
    ]
  },
  "TEMPERATURE_DIFFERENCE": {
    "baseUnit": "C",
    "units": [
      {"name": "C", "factor": 1.0, "offset": 0.0},
      {"name": "F", "factor": 0.555555555555556, "offset": 0.0},
      {"name": "K", "factor": 1.0, "offset": 0.0},
      {"name": "R", "factor": 0.555555555555556, "offset": 0.0}
    ]
  },
  "THERMAL_CONDUCTANCE": {
    "baseUnit": "W/m2-C",
    "units": [
      {"name": "Btu/ft2-h-F", "factor": 5.67826334111349, "offset": 0.0},
      {"name": "cal/m2-h-C", "factor": 0.001163, "offset": 0.0},
      {"name": "W/m2-C", "factor": 1.0, "offset": 0.0},
      {"name": "W/m2-K", "factor": 1.0, "offset": 0.0}
    ]
  },
  "THERMAL_CONDUCTIVITY": {
    "baseUnit": "W/m-C",
    "units": [
      {"name": "Btu/ft-h-R", "factor": 1.73073466637139, "offset": 0.0},
      {"name": "cal/m-h-K", "factor": 0.001163, "offset": 0.0},
      {"name": "W/m-C", "factor": 1.0, "offset": 0.0},
      {"name": "W/m-K", "factor": 1.0, "offset": 0.0}
    ]
  },
  "THERMAL_EXPANSION": {
    "baseUnit": "1/C",
    "units": [
      {"name": "1/C", "factor": 1.0, "offset": 0.0},
      {"name": "1/F", "factor": 1.8, "offset": 0.0},
      {"name": "1/K", "factor": 1.0, "offset": 0.0},
      {"name": "1/R", "factor": 1.8, "offset": 0.0}
    ]
  },
  "TIME": {
    "baseUnit": "s",
    "units": [
      {"name": "1/rpm", "factor": 60.0, "offset": 0.0},
      {"name": "d", "factor": 86400.0, "offset": 0.0},
      {"name": "h", "factor": 3600.0, "offset": 0.0},
      {"name": "M", "factor": 60.0, "offset": 0.0},
      {"name": "s", "factor": 1.0, "offset": 0.0}
    ]
  },
  "TORQUE": {
    "baseUnit": "Nm",
    "units": [
      {"name": "ft-lb", "factor": 1.3558180656, "offset": 0.0},
      {"name": "Nm", "factor": 1.0, "offset": 0.0}
    ]
  },
  "VALVEDIAMETER": {
    "baseUnit": "m",
    "units": [
      {"name": "1/64in", "factor": 0.000396875, "offset": 0.0},
      {"name": "cm", "factor": 0.01, "offset": 0.0},
      {"name": "ft", "factor": 0.3048, "offset": 0.0},
      {"name": "in", "factor": 0.0254, "offset": 0.0},
      {"name": "km", "factor": 1000.0, "offset": 0.0},
      {"name": "m", "factor": 1.0, "offset": 0.0},
      {"name": "MILES", "factor": 1609.344, "offset": 0.0},
      {"name": "mm", "factor": 0.001, "offset": 0.0}
    ]
  },
  "VELOCITY": {
    "baseUnit": "m/s",
    "units": [
      {"name": "ft/h", "factor": 8.46666666666667e-05, "offset": 0.0},
      {"name": "ft/s", "factor": 0.3048, "offset": 0.0},
      {"name": "m/h", "factor": 0.000277777777777778, "offset": 0.0},
      {"name": "m/s", "factor": 1.0, "offset": 0.0},
      {"name": "miles/h", "factor": 0.44704, "offset": 0.0},
      {"name": "mph", "factor": 0.44704, "offset": 0.0}
    ]
  },
  "VOLUME/MASS": {
    "baseUnit": "m3/kg",
    "units": [
      {"name": "cm3/g", "factor": 0.001, "offset": 0.0},
      {"name": "ft3/lb", "factor": 0.0624279605761446, "offset": 0.0},
      {"name": "in3/lb", "factor": 3.61272920000837e-05, "offset": 0.0},
      {"name": "m3/kg", "factor": 1.0, "offset": 0.0}
    ]
  },
  "VOLUME/MOL": {
    "baseUnit": "m3/mol",
    "units": [
      {"name": "cm3/mol", "factor": 1e-06, "offset": 0.0},
      {"name": "ft3/lbmol", "factor": 6.243e-05, "offset": 0.0},
      {"name": "L/mol", "factor": 0.001, "offset": 0.0},
      {"name": "m3/mol", "factor": 1.0, "offset": 0.0}
    ]
  },
  "VOLUME/REVOLUTION": {
    "baseUnit": "m3/R",
    "units": [
      {"name": "ft3/R", "factor": 0.028316846592, "offset": 0.0},
      {"name": "m3/R", "factor": 1.0, "offset": 0.0}
    ]
  },
  "WAX_VOLUME": {
    "baseUnit": "m3",
    "units": [
      {"name": "bbl", "factor": 0.158987, "offset": 0.0},
      {"name": "cm3", "factor": 1e-06, "offset": 0.0},
      {"name": "ft3", "factor": 0.028316846592, "offset": 0.0},
      {"name": "L", "factor": 0.001, "offset": 0.0},
      {"name": "m3", "factor": 1.0, "offset": 0.0},
      {"name": "USgal", "factor": 0.003786, "offset": 0.0}
    ]
  },
};

/**
 * 显示单位制预设：把工程上会一起出现的单位打包成一套。
 * 键是量纲名，值是单位名；查不到的量纲回退到该量纲的 baseUnit。
 * 预设在运行时校验（见 selfCheck），确保每个引用都真实存在于 QUANTITIES。
 */
export const UNIT_SYSTEMS = {
  SI: {
    label: 'SI（国际单位）',
    units: {
      LENGTH: 'm', PRESSURE: 'Pa', TEMPERATURE: 'C', 'MASS/TIME': 'kg/s',
      DENSITY: 'kg/m3', DYNAMIC_VISCOSITY: 'N-s/m2',
      'LIQ_VOLUME/TIME': 'm3/s', 'GAS_VOLUME/TIME': 'm3/s',
      LIQ_STDFLOWRATE: 'Sm3/s', GAS_STDFLOWRATE: 'Sm3/s',
      TIME: 's', VELOCITY: 'm/s', FORCE: 'N', POWER: 'W',
      'MASS/LENGTH': 'kg/m', FRACTION: '-', SURFACE_TENSION: 'N/m',
      'PRESSURE/TIME': 'Pa/s', PRESSURE_DIFFERENCE: 'Pa',
      AREA: 'm2', 'ENTHALPY/MASS': 'J/kg', MASS: 'kg',
    },
  },
  OILFIELD: {
    label: 'Oilfield（油田英制）',
    units: {
      LENGTH: 'ft', PRESSURE: 'psia', TEMPERATURE: 'F', 'MASS/TIME': 'lb/s',
      DENSITY: 'lb/ft3', DYNAMIC_VISCOSITY: 'CP',
      'LIQ_VOLUME/TIME': 'bbl/d', 'GAS_VOLUME/TIME': 'ft3/d',
      LIQ_STDFLOWRATE: 'STB/d', GAS_STDFLOWRATE: 'MMscf/d',
      TIME: 'h', VELOCITY: 'ft/s', FORCE: 'lbf', POWER: 'hp',
      'MASS/LENGTH': 'lb/ft', FRACTION: '-', SURFACE_TENSION: 'dyne/cm',
      'PRESSURE/TIME': 'psi/s', PRESSURE_DIFFERENCE: 'psi',
      AREA: 'ft2', MASS: 'lb',
    },
  },
  METRIC_OIL: {
    label: 'Metric oil（公制油田）',
    units: {
      LENGTH: 'm', PRESSURE: 'bara', TEMPERATURE: 'C', 'MASS/TIME': 'kg/s',
      DENSITY: 'kg/m3', DYNAMIC_VISCOSITY: 'CP',
      'LIQ_VOLUME/TIME': 'm3/d', 'GAS_VOLUME/TIME': 'm3/d',
      LIQ_STDFLOWRATE: 'Sm3/d', GAS_STDFLOWRATE: 'Sm3/d',
      TIME: 'd', VELOCITY: 'm/s', FORCE: 'N', POWER: 'kW',
      'MASS/LENGTH': 'kg/m', FRACTION: '%', SURFACE_TENSION: 'mN/m',
      'PRESSURE/TIME': 'bar/s', PRESSURE_DIFFERENCE: 'bar',
      AREA: 'm2', MASS: 'kg',
    },
  },
};

/** 量纲名的规范化：`MASS/TIME` 与 `mass/time` 视为同一量纲。 */
export function normaliseQuantity(name) {
  if (!name) return null;
  const key = String(name).trim().toUpperCase();
  return Object.prototype.hasOwnProperty.call(QUANTITIES, key) ? key : null;
}

/** 列出某量纲可用的单位名（未知量纲返回空数组，不抛）。 */
export function unitsOf(quantity) {
  const key = normaliseQuantity(quantity);
  if (!key) return [];
  return QUANTITIES[key].units.map((u) => u.name);
}

/** 取 (quantity, unit) 记录；缺失返回 null。 */
function unitRecord(quantity, unit) {
  const key = normaliseQuantity(quantity);
  if (!key) return null;
  const found = QUANTITIES[key].units.find((u) => u.name === unit);
  return found ? { quantity: key, ...found } : null;
}

/** 基准单位值 -> 指定单位值：value_u = (value_base - offset) / factor。 */
export function fromBase(quantity, unit, valueBase) {
  const rec = unitRecord(quantity, unit);
  if (!rec || rec.factor === 0) return null;
  if (!Number.isFinite(valueBase)) return null;
  return (valueBase - rec.offset) / rec.factor;
}

/** 指定单位值 -> 基准单位值：value_base = value_u * factor + offset。 */
export function toBase(quantity, unit, value) {
  const rec = unitRecord(quantity, unit);
  if (!rec) return null;
  if (!Number.isFinite(value)) return null;
  return value * rec.factor + rec.offset;
}

/**
 * 任意两个单位之间的换算（先折回基准再展开）。
 * 返回 null 表示量纲/单位不可识别——调用方必须显式处理，不许静默用原值。
 */
export function convert(quantity, fromUnit, toUnit, value) {
  if (!Number.isFinite(value)) return null;
  if (fromUnit === toUnit) return unitRecord(quantity, fromUnit) ? value : null;
  const base = toBase(quantity, fromUnit, value);
  if (base === null) return null;
  return fromBase(quantity, toUnit, base);
}

/** 某量纲在单位制预设下使用的单位名（给输入框后缀用）。 */
export function unitFor(quantity, system) {
  const preset = UNIT_SYSTEMS[system];
  const key = normaliseQuantity(quantity);
  if (!preset || !key) return null;
  return preset.units[key] || QUANTITIES[key].baseUnit;
}

/** 按单位制预设换算：kernel 基准值 -> {value, unit}；量纲未知时 unit=null。 */
export function displayValue(quantity, system, valueBase) {
  const key = normaliseQuantity(quantity);
  const unit = unitFor(quantity, system);
  if (!key || !unit || !Number.isFinite(valueBase)) return { value: valueBase, unit: null };
  const out = fromBase(key, unit, valueBase);
  return { value: out === null ? valueBase : out, unit };
}

/** 显示值 -> kernel 基准值；量纲未知时原样返回。 */
export function kernelValue(quantity, system, valueShown) {
  const key = normaliseQuantity(quantity);
  const unit = unitFor(quantity, system);
  if (!key || !unit) return valueShown;
  const out = toBase(key, unit, valueShown);
  return out === null ? valueShown : out;
}

/** 带单位的格式化：4 位有效数字，极端量级切工程记数法。 */
export function formatWithUnit(quantity, system, valueBase, digits = 4) {
  const { value, unit } = displayValue(quantity, system, valueBase);
  if (unit === null || !Number.isFinite(value)) return String(valueBase);
  const abs = Math.abs(value);
  let text;
  if (abs !== 0 && (abs < 1e-3 || abs >= 1e6)) {
    text = value.toExponential(Math.max(0, digits - 1));
  } else {
    text = Number(value.toPrecision(digits)).toString();
  }
  return `${text} ${unit}`;
}

/**
 * 自己校验：每个预设引用的 (量纲,单位) 都必须真实存在，且同量纲内单位名唯一。
 * 违反时返回问题列表（空数组 = 干净）。GUI 启动时断言，避免预设写错单位名后静默回退。
 */
export function selfCheck() {
  const problems = [];
  for (const [sys, preset] of Object.entries(UNIT_SYSTEMS)) {
    for (const [qty, unit] of Object.entries(preset.units)) {
      const key = normaliseQuantity(qty);
      if (!key) { problems.push(`${sys}: 未知量纲 ${qty}`); continue; }
      if (!QUANTITIES[key].units.some((u) => u.name === unit)) {
        problems.push(`${sys}: ${qty} 没有单位 ${unit}`);
      }
    }
  }
  for (const [qty, def] of Object.entries(QUANTITIES)) {
    const seen = new Set();
    for (const u of def.units) {
      if (seen.has(u.name)) problems.push(`${qty}: 单位 ${u.name} 重复`);
      seen.add(u.name);
    }
    if (!def.units.some((u) => u.name === def.baseUnit)) {
      problems.push(`${qty}: 基准单位 ${def.baseUnit} 不在单位表内`);
    }
  }
  return problems;
}

/** 覆盖面自检：{quantities, units} 计数。 */
export function coverage() {
  const names = Object.keys(QUANTITIES);
  return {
    quantities: names.length,
    units: names.reduce((n, k) => n + QUANTITIES[k].units.length, 0),
  };
}
