/**
 * OLGA 关键字目录（GUI 显示/校验层）。
 *
 * 数据来源：OLGA 厂商自带的关键字元数据（关键字、默认值、是否必需、类型、单位、说明）。
 * 29 个 section / 2228 条关键字，
 * `cfBlock` 是与之对应的 ChuanFlow 字典块名（能对上才写，对不上是 null）。
 *
 * 用途（不是运行时依赖，是**自检与并列参照**）：
 *   1. `alignReport()` —— 逐块比对 OLGA 的关键字集合与本仓库 dictBlocks 注册表，
 *      给出「OLGA 有、我们没有」「我们有、OLGA 没有」两张表，供 §5.x 增量立项;
 *   2. `lookup(word)` —— GUI 关键字搜索框/悬浮提示用，显示厂商原始说明；
 *   3. 不参与求解：内核只读 case 字典，本模块是标签与文档源。
 *
 * 纯数据 + 纯函数，无 DOM、无 Tauri。
 */

/** section -> {olgaBlock, cfBlock, count, keywords:[{name,type,default,required,unit,desc}]} */
export const OLGA_BLOCKS = {
 "ASCController": {
  "olgaBlock": "ASCController",
  "cfBlock": null,
  "count": 25,
  "keywords": [
   {
    "name": "AMP1",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Anti Surge Controller amplification (proportional term). Used for negative deviation from setpoint."
   },
   {
    "name": "AMP2",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Anti Surge Controller amplification (proportional term). Used for positive deviation from setpoint."
   },
   {
    "name": "BIAS",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Initial output signal."
   },
   {
    "name": "CLOSINGTIME",
    "type": "Real",
    "default": "10.0",
    "required": false,
    "unit": "s",
    "desc": "Time required to change valve settings or compressor speed from maximum to minimum value."
   },
   {
    "name": "DELAY",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "s",
    "desc": "Time from when the measured value is read to when it is used by the controller."
   },
   {
    "name": "DERIVATIVECONST",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "s",
    "desc": "Coefficient in front of the derivative term of a PID controller."
   },
   {
    "name": "DTPLOT",
    "type": "Real",
    "default": "0",
    "required": false,
    "unit": "s",
    "desc": "Interval for update of server data."
   },
   {
    "name": "EXPOSE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "NoUnit",
    "desc": "States which keys should be made available as input variables on the OPC server."
   },
   {
    "name": "INTEGRALCONST",
    "type": "Real",
    "default": "1.0E+10",
    "required": false,
    "unit": "s",
    "desc": "Coefficient in front of the integral of PID controllers. It represents a characteristic time. N.b., it is the inverse of the coefficient which appears in the expression for the output signal. If the non-linear option is chosen, this is an array as a function of the ERROR array."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "MANUALOUTPUT",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Manual output."
   },
   {
    "name": "MAXCHANGE",
    "type": "Real",
    "default": "0.2",
    "required": false,
    "unit": "NoUnit",
    "desc": "Analog controller: Maximum allowed change in controller output signal from one time-step to the next. This restriction is used by the time-step control. If the change in output exceeds this value, OLGA will go back to the previous point in time and integrate with a shorter time-step. Digital control"
   },
   {
    "name": "MAXSIGNAL",
    "type": "Real",
    "default": "1.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Maximum output signal."
   },
   {
    "name": "MINSIGNAL",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Minimum output signal."
   },
   {
    "name": "MODE",
    "type": "SymbolList",
    "default": "EXTERNALSETPOINT",
    "required": true,
    "unit": "NoUnit",
    "desc": "AUTOMATIC: The setpoint is defined on the controller. MANUAL: The controller output is given by key MANUALOUTPUT. EXTERNALSIGNAL: The controller output is given by the controller connected to the SIGNAL terminal. EXTERNALSETPOINT the setpoint is given by the controller connected to the SETPOINT term"
   },
   {
    "name": "NORMRANGE",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "For normalized controllers (used together with AMPLIFICATION). Indicates measuring range for input to controller."
   },
   {
    "name": "OPENINGTIME",
    "type": "Real",
    "default": "10.0",
    "required": false,
    "unit": "s",
    "desc": "Time required to change valve settings or compressor speed from minimum to maximum value."
   },
   {
    "name": "SAMPLETIME",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "s",
    "desc": "Time interval between each sampling of input. Activates digital controller option."
   },
   {
    "name": "SETPOINT",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Setpoint values."
   },
   {
    "name": "STROKETIME",
    "type": "Real",
    "default": "10.0",
    "required": false,
    "unit": "s",
    "desc": "Stroke or actuator time. Time required to change valve settings or compressor speed from minimum to maximum value and vice versa."
   },
   {
    "name": "TIME",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "s",
    "desc": "Time series for the SETPOINT key."
   },
   {
    "name": "TIMESTEPCONTROL",
    "type": "Symbol",
    "default": "ON",
    "required": true,
    "unit": "NoUnit",
    "desc": "If TIMESTEPCONTROL=OFF the time step control is bypassed. If STROKETIME is less than DTMIN the time step control is also bypassed."
   },
   {
    "name": "VARIABLE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "ValueUnitPair",
    "desc": "List of variables to be printed. Units may be specified."
   },
   {
    "name": "VARIABLE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "ValueUnitPair",
    "desc": "List of variables to be printed. Units may be specified."
   },
   {
    "name": "VARIABLE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "ValueUnitPair",
    "desc": "List of variables to be printed. Units may be specified."
   }
  ]
 },
 "AlgebraicController": {
  "olgaBlock": "AlgebraicController",
  "cfBlock": null,
  "count": 19,
  "keywords": [
   {
    "name": "BIAS",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Initial output signal."
   },
   {
    "name": "CLOSINGTIME",
    "type": "Real",
    "default": "10.0",
    "required": false,
    "unit": "s",
    "desc": "Time required to change valve settings or compressor speed from maximum to minimum value."
   },
   {
    "name": "COMBINEVARIABLES",
    "type": "Symbol",
    "default": "ON",
    "required": true,
    "unit": "NoUnit",
    "desc": "Switch for use of more  than one variable in the input."
   },
   {
    "name": "DTPLOT",
    "type": "Real",
    "default": "0",
    "required": false,
    "unit": "s",
    "desc": "Interval for update of server data."
   },
   {
    "name": "EXPOSE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "NoUnit",
    "desc": "States which keys should be made available as input variables on the OPC server."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "MANUALOUTPUT",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Manual output."
   },
   {
    "name": "MAXCHANGE",
    "type": "Real",
    "default": "0.2",
    "required": false,
    "unit": "NoUnit",
    "desc": "Analog controller: Maximum allowed change in controller output signal from one time-step to the next. This restriction is used by the time-step control. If the change in output exceeds this value, OLGA will go back to the previous point in time and integrate with a shorter time-step. Digital control"
   },
   {
    "name": "MAXSIGNAL",
    "type": "Real",
    "default": "1.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Maximum output signal."
   },
   {
    "name": "MINSIGNAL",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Minimum output signal."
   },
   {
    "name": "MODE",
    "type": "SymbolList",
    "default": "EXTERNALSETPOINT",
    "required": true,
    "unit": "NoUnit",
    "desc": "AUTOMATIC: The setpoint is defined on the controller. MANUAL: The controller output is given by key MANUALOUTPUT. EXTERNALSIGNAL: The controller output is given by the controller connected to the SIGNAL terminal. EXTERNALSETPOINT the setpoint is given by the controller connected to the SETPOINT term"
   },
   {
    "name": "OPENINGTIME",
    "type": "Real",
    "default": "10.0",
    "required": false,
    "unit": "s",
    "desc": "Time required to change valve settings or compressor speed from minimum to maximum value."
   },
   {
    "name": "STROKETIME",
    "type": "Real",
    "default": "10.0",
    "required": false,
    "unit": "s",
    "desc": "Stroke or actuator time. Time required to change valve settings or compressor speed from minimum to maximum value and vice versa."
   },
   {
    "name": "TIME",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "s",
    "desc": "Time series for the SETPOINT key."
   },
   {
    "name": "TIMESTEPCONTROL",
    "type": "Symbol",
    "default": "ON",
    "required": true,
    "unit": "NoUnit",
    "desc": "If TIMESTEPCONTROL=OFF the time step control is bypassed. If STROKETIME is less than DTMIN the time step control is also bypassed."
   },
   {
    "name": "VARIABLE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "ValueUnitPair",
    "desc": "List of variables to be printed. Units may be specified."
   },
   {
    "name": "VARIABLE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "ValueUnitPair",
    "desc": "List of variables to be printed. Units may be specified."
   },
   {
    "name": "VARIABLE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "ValueUnitPair",
    "desc": "List of variables to be printed. Units may be specified."
   },
   {
    "name": "VARIABLEFUNCTION",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "For use when one or more variables are specified. The values of the variables are subject to the operator specified. The first operator is used on the first operand(s)=INPSIG terminal(s). The second operator is used on the result for the first operation and possibly any additional INPSIG terminal."
   }
  ]
 },
 "Annulus": {
  "olgaBlock": "Annulus",
  "cfBlock": "annulus",
  "count": 48,
  "keywords": [
   {
    "name": "ABSPOSITION",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Position where the variable will be plotted. Absolute position. Distance from bundle start position"
   },
   {
    "name": "ABSPOSITION",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Position where the variable will be plotted. Absolute position. Distance from bundle start position"
   },
   {
    "name": "CAPACITY",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "J/kg-C",
    "desc": "Heat capacity of ambient fluid. If HOUTEROPTION is AIR, 1005 J/KG-K is used. If HOUTEROPTION is WATER, 3978 J/KG-K is used. Input can either be a single value (constant along bundle length), two values (length-interpolated) or given explicitly for each section."
   },
   {
    "name": "CONDUCTIVITY",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "W/m-C",
    "desc": "Thermal conductivity of ambient fluid. If HOUTEROPTION is AIR, 0.0251 W/mK is used. If HOUTEROPTION is WATER, 0.587 W/mK is used. Input can either be a single value (constant along bundle length), two values (length-interpolated) or given explicitly for each section."
   },
   {
    "name": "DENSITY",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "kg/m3",
    "desc": "Density of ambient fluid. If HOUTEROPTION is AIR, 1.217 kg/m3 is used. If HOUTEROPTION is WATER, 1028.4 kg/m3 is used. Input can either be a single value (constant along bundle length), two values (length-interpolated) or given explicitly for each section."
   },
   {
    "name": "DTPLOT",
    "type": "Real",
    "default": "0",
    "required": false,
    "unit": "s",
    "desc": "Interval for update of server data."
   },
   {
    "name": "EMISSIVITY",
    "type": "Real",
    "default": "0",
    "required": false,
    "unit": "-",
    "desc": "The emissivity is a measure of the ability of a material to emit heat by radiation. It is given as the ratio of energy radiated by a particular material to energy radiated by a black body at the same temperature."
   },
   {
    "name": "EXPANSION",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "1/C",
    "desc": "Thermal expansion coefficient of ambient fluid. If HOUTEROPTION is AIR, 3.47E-3 1/K is used. If HOUTEROPTION is WATER, 1.72E-4 1/K is used. Input can either be a single value (constant along bundle length), two values (length-interpolated) or given explicitly for each section."
   },
   {
    "name": "FLOWPATH",
    "type": "Symbol",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Label of a FLOWPATH that resides inside the BUNDLE."
   },
   {
    "name": "FROM",
    "type": "Symbol",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Label of the POSITION on the FLOWPATH where it enters the BUNDLE."
   },
   {
    "name": "HAMBIENT",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "W/m2-C",
    "desc": "Mean heat transfer coefficient on outer wall surface. Input can either be a single value (constant along bundle length) or given explicitly for each section."
   },
   {
    "name": "HAMBIENTTABLE",
    "type": "Symbol",
    "default": "",
    "required": false,
    "unit": "W/m2-C",
    "desc": "Table with mean heat transfer coefficient on outer wall surface. Type of table determines the INTERPOLATION used assigning values. If position is outside XVALUE in table, the coefficient is held constant."
   },
   {
    "name": "HOUTEROPTION",
    "type": "Symbol",
    "default": "HGIVEN",
    "required": true,
    "unit": "NoUnit",
    "desc": "Option for ambient heat transfer coefficient."
   },
   {
    "name": "INHAMBIENT",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "W/m2-C",
    "desc": "Overall heat transfer coefficient at the inlet of the first pipe in a pipeline section where interpolation is used for overall heat transfer coefficient."
   },
   {
    "name": "INTAMBIENT",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "C",
    "desc": "Ambient temperature at the inlet of the first pipe in a branch where interpolation is used for ambient temperature."
   },
   {
    "name": "INTERPOLATION",
    "type": "Symbol",
    "default": "SECTIONWISE",
    "required": true,
    "unit": "NoUnit",
    "desc": "Type of interpolation used to calculate the ambient temperature and outer heat transfer coefficient. Note that the INTERPOLATION key is not used in TAMBIENTTABLE and HAMBIENTTABLE, as the interpolation is given by the type of table. Also outer heat transfer coefficient is only affected by the INTERP"
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "OUTERHVALUE",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "W/m2-C",
    "desc": "Heat transfer coefficient at the wall surface of a branch to the bulk fluid in the carrier line. Forced/free convection will be applied if this key is not defined."
   },
   {
    "name": "OUTHAMBIENT",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "W/m2-C",
    "desc": "Overall heat transfer coefficient at the outlet of the last pipe in a pipeline section where interpolation is used for overall heat transfer coefficient."
   },
   {
    "name": "OUTTAMBIENT",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "C",
    "desc": "Ambient temperature at the outlet of the last pipe in a pipeline section where interpolation is used for ambient temperature."
   },
   {
    "name": "RADIATION",
    "type": "RealList",
    "default": "0",
    "required": false,
    "unit": "W/m2",
    "desc": "Heat flux into solid due to external radiation."
   },
   {
    "name": "RADIATIONSERIES",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "W/m2",
    "desc": "List of reference to TIMESERIES keywords. The value of each time series is scaled with a corresponding factor in RADIATIONSERIESFACTOR and added to the heat flux defined in RADIATION."
   },
   {
    "name": "SECTIONNUMBER",
    "type": "IntegerList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Section numbers in bundle definition where the variables will be plotted."
   },
   {
    "name": "SECTIONNUMBER",
    "type": "IntegerList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Section numbers in bundle definition where the variables will be plotted."
   },
   {
    "name": "SOILSURFACELEVEL",
    "type": "Real",
    "default": "0",
    "required": false,
    "unit": "m",
    "desc": "Vertical level that defines the surface of the soil."
   },
   {
    "name": "SOILTEMPERATURE",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "C",
    "desc": "Temperature at SOILTEMPLEVEL (or lowest vertical position of cross section.)"
   },
   {
    "name": "SOILTEMPLEVEL",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Vertical level where the soil temperature is given. If this key is not used, the lowest vertical position of the cross section is used."
   },
   {
    "name": "SOILVERTBOUND",
    "type": "Symbol",
    "default": "NOFLUX",
    "required": true,
    "unit": "NoUnit",
    "desc": "Ambient conditions for boundaries between SOILSURFACELEVEL and SOILTEMPLEVEL. When NOFLUX is used, there is no heat flow across external boundaries. For FIXEDTEMP, the temperature is determined by SOILTEMPERATURE. FIXEDTEMP is always used for boundaries at or below SOILTEMPLEVEL."
   },
   {
    "name": "TAMBIENT",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "C",
    "desc": "Ambient temperature. Input can either be a single value (constant along bundle length) or given explicitly for each section."
   },
   {
    "name": "TAMBIENTSERIES",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "C",
    "desc": "List of reference to TIMESERIES keywords. The value of each time series is scaled with a corresponding factor in TAMBSERIESFACTOR and added as an increment to the temperature defined in TAMBIENT or INTAMBIENT/OUTTAMBIENT."
   },
   {
    "name": "TAMBIENTTABLE",
    "type": "Symbol",
    "default": "",
    "required": false,
    "unit": "C",
    "desc": "Table with ambient temperatures. Type of table determines the INTERPOLATION used assigning values. If position is outside XVALUE in table, the temperature is held constant."
   },
   {
    "name": "TAMBSERIESFACTOR",
    "type": "RealList",
    "default": "1",
    "required": false,
    "unit": "NoUnit",
    "desc": "List of factors to be used to scale ambient temperature time series in TAMBIENTSERIES. Note that this key also introduces the unit of the function."
   },
   {
    "name": "TO",
    "type": "Symbol",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Label of the POSITION on the FLOWPATH where it exits the BUNDLE."
   },
   {
    "name": "TYPE",
    "type": "Symbol",
    "default": "VERTICALPOINTS",
    "required": true,
    "unit": "NoUnit",
    "desc": "Type of ambient data input. If TYPE = VERTICALPOINTS, ambient heat transfer coefficient, ambient temperature, radiation and emissivity will be linearly interpolated in the vertical axis between AMBIENTDATA definitions. For TYPE = SIMPLEBURIED, only a single AMBIENTDATA can be defined but different a"
   },
   {
    "name": "VARIABLE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "ValueUnitPair",
    "desc": "List of variables to be printed. Units may be specified."
   },
   {
    "name": "VARIABLE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "ValueUnitPair",
    "desc": "List of variables to be printed. Units may be specified."
   },
   {
    "name": "VARIABLE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "ValueUnitPair",
    "desc": "List of variables to be printed. Units may be specified."
   },
   {
    "name": "VELOCITY",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "m/s",
    "desc": "Speed of ambient fluid. If HOUTEROPTION is AIR, default is 4 m/s. If HOUTEROPTION is WATER, default is 1 m/s. Input can either be a single value (constant along bundle length), two values (length-interpolated) or given explicitly for each section."
   },
   {
    "name": "VERTPOS",
    "type": "Real",
    "default": "0",
    "required": false,
    "unit": "m",
    "desc": "Vertical position of given ambient conditions."
   },
   {
    "name": "VISCOSITY",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "N-s/m2",
    "desc": "Viscosity of ambient fluid. If HOUTEROPTION is AIR, 1.78E-5 N-s/m2 is used. If HOUTEROPTION is WATER, 1.40E-3 N-s/m2 is used. Input can either be a single value (constant along bundle length), two values (length-interpolated) or given explicitly for each section."
   },
   {
    "name": "XOFFSET",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "m",
    "desc": "The component's displacement along the x-axis relative to the center of the bundle."
   },
   {
    "name": "XPOS",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "List of X coordinates where the variables are plotted"
   },
   {
    "name": "XPOS",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "List of X coordinates where the variables are plotted"
   },
   {
    "name": "XPOS",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "List of X coordinates where the variables are plotted"
   },
   {
    "name": "YOFFSET",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "m",
    "desc": "The component's displacement along the y-axis relative to the center of the bundle."
   },
   {
    "name": "YPOS",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "List of Y coordinates where the variables are plotted"
   },
   {
    "name": "YPOS",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "List of Y coordinates where the variables are plotted"
   },
   {
    "name": "YPOS",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "List of Y coordinates where the variables are plotted"
   }
  ]
 },
 "BitNode": {
  "olgaBlock": "BitNode",
  "cfBlock": null,
  "count": 30,
  "keywords": [
   {
    "name": "ANNULUSLIST",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "List of annuli that compose the drill path."
   },
   {
    "name": "CLINGINGFAC",
    "type": "RealList",
    "default": "0.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Tuning factor applied to the clinging constant."
   },
   {
    "name": "COILEDDRILLING",
    "type": "Symbol",
    "default": "NO",
    "required": true,
    "unit": "NoUnit",
    "desc": "Yes if coiled tubing drilling. Default NO"
   },
   {
    "name": "DTPLOT",
    "type": "Real",
    "default": "0",
    "required": false,
    "unit": "s",
    "desc": "Interval for update of server data."
   },
   {
    "name": "DTPLOT",
    "type": "Real",
    "default": "0",
    "required": false,
    "unit": "s",
    "desc": "Interval for update of server data."
   },
   {
    "name": "EFFICIENCY",
    "type": "RealList",
    "default": "0.1",
    "required": false,
    "unit": "-",
    "desc": "The fraction of the drill string power required to cut rock."
   },
   {
    "name": "EXPOSE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "NoUnit",
    "desc": "States which keys should be made available as input variables on the OPC server."
   },
   {
    "name": "FRACTIONTOBIT",
    "type": "RealList",
    "default": "0.4",
    "required": false,
    "unit": "-",
    "desc": "The fraction of heat generated at bit position during drilling, the rest of the heat is distributed along the drill string."
   },
   {
    "name": "HEAVE",
    "type": "SymbolList",
    "default": "OFF",
    "required": true,
    "unit": "NoUnit",
    "desc": "ON, OFF"
   },
   {
    "name": "HOLEDIAMETER",
    "type": "RealList",
    "default": "0.0",
    "required": false,
    "unit": "m",
    "desc": "Diameter of hole being drilled"
   },
   {
    "name": "INCLINATION",
    "type": "RealList",
    "default": "0.0",
    "required": false,
    "unit": "degree",
    "desc": "Inclination angle from vertical down direction"
   },
   {
    "name": "INITBITMD",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Initial position of bit (measured depth from stand node). Default = INITDRILLEDMD"
   },
   {
    "name": "INITDRILLEDMD",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "m",
    "desc": "Initial drilled measured depth. Default, out of hole."
   },
   {
    "name": "INNERDIAMOFFSET",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "m",
    "desc": "Inner diameter offset of drill string tool joints"
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "OUTERDIAMOFFSET",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "m",
    "desc": "Outer diameter offset of drill string tool joints"
   },
   {
    "name": "OUTPUT",
    "type": "SymbolList",
    "default": "<None>",
    "required": true,
    "unit": "NoUnit",
    "desc": "Choose visibility for output variable. <None>: Output is only used internally for signal connections. OPC: The output will be visible on the OPC server (if SERVEROPTIONS is specified). FILE: Output is written to the trend plot file."
   },
   {
    "name": "ROP",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "m/s",
    "desc": "Rate of penetration ( PARTICLEFLOW key on OPTIONS keyword should be turned on when drilling )"
   },
   {
    "name": "ROTATION",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "rpm",
    "desc": "Rotational speed of the drill string"
   },
   {
    "name": "STANDLENGTH",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "m",
    "desc": "Length of one drill stand"
   },
   {
    "name": "SURFACEWALLTEMP",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "C",
    "desc": "Temperature of the drill string above the stand node."
   },
   {
    "name": "TIME",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "s",
    "desc": "Time series for the SETPOINT key."
   },
   {
    "name": "TORQUE",
    "type": "RealList",
    "default": "0.0",
    "required": false,
    "unit": "Nm",
    "desc": "Drill string torque"
   },
   {
    "name": "TRANSMITTER",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Transmitter for which the variable is to be plotted."
   },
   {
    "name": "TRANSMITTER",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Transmitter for which the variable is to be plotted."
   },
   {
    "name": "VARIABLE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "ValueUnitPair",
    "desc": "List of variables to be printed. Units may be specified."
   },
   {
    "name": "VARIABLE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "ValueUnitPair",
    "desc": "List of variables to be printed. Units may be specified."
   },
   {
    "name": "VARIABLE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "ValueUnitPair",
    "desc": "List of variables to be printed. Units may be specified."
   },
   {
    "name": "VARIABLE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "ValueUnitPair",
    "desc": "List of variables to be printed. Units may be specified."
   }
  ]
 },
 "CascadeController": {
  "olgaBlock": "CascadeController",
  "cfBlock": null,
  "count": 35,
  "keywords": [
   {
    "name": "AMPLIFICATION",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "PID amplification factor. If the non-linear option is chosen, this is an array as a function of the ERROR array."
   },
   {
    "name": "AVERAGETIME",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "s",
    "desc": "For use with EXTENDED CASCADE controller. Average time for the moving averaging function of the primary controller variable."
   },
   {
    "name": "BIAS",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Initial output signal."
   },
   {
    "name": "CLOSINGTIME",
    "type": "Real",
    "default": "10.0",
    "required": false,
    "unit": "s",
    "desc": "Time required to change valve settings or compressor speed from maximum to minimum value."
   },
   {
    "name": "CONSTONE",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "1/s",
    "desc": "For use with EXTENDED CASCADE controller: Constant C1."
   },
   {
    "name": "CONSTSWITCH",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "For use with EXTENDED CASCADE controller: Switching value for using C1 and C2."
   },
   {
    "name": "CONSTTWO",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "1/s",
    "desc": "For use with EXTENDED CASCADE controller: Constant C2."
   },
   {
    "name": "DEFAULTINPUT",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Setpoint for INACTIVEMODE=DEFAULTMODE."
   },
   {
    "name": "DELAY",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "s",
    "desc": "Time from when the measured value is read to when it is used by the controller."
   },
   {
    "name": "DERIVATIVECONST",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "s",
    "desc": "Coefficient in front of the derivative term of a PID controller."
   },
   {
    "name": "DTPLOT",
    "type": "Real",
    "default": "0",
    "required": false,
    "unit": "s",
    "desc": "Interval for update of server data."
   },
   {
    "name": "ERROR",
    "type": "RealList",
    "default": "0.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Activate the non-linear option for the PID. Coefficients are given as an array of values representing each value in ERROR. Error is the deviation."
   },
   {
    "name": "EXPOSE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "NoUnit",
    "desc": "States which keys should be made available as input variables on the OPC server."
   },
   {
    "name": "EXTENDED",
    "type": "Symbol",
    "default": "OFF",
    "required": true,
    "unit": "NoUnit",
    "desc": "Select ON to use the EXTENDED CASCADE controller."
   },
   {
    "name": "INACTIVEMODE",
    "type": "Symbol",
    "default": "NORMAL",
    "required": true,
    "unit": "NoUnit",
    "desc": "Specifies how the controller acts when it is deactivated by a selector or override controller. ONHOLD: Keeps output value from before the controller was deactivated. INTERLOCK: The cascade controller gets feedback on the output signal calculated by the connected controller. When the cascade controll"
   },
   {
    "name": "INITIALSETPOINT",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Initial setpoint for extended cascade."
   },
   {
    "name": "INTEGRALCONST",
    "type": "Real",
    "default": "1.0E+10",
    "required": false,
    "unit": "s",
    "desc": "Coefficient in front of the integral of PID controllers. It represents a characteristic time. N.b., it is the inverse of the coefficient which appears in the expression for the output signal. If the non-linear option is chosen, this is an array as a function of the ERROR array."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "MANUALOUTPUT",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Manual output."
   },
   {
    "name": "MAXCHANGE",
    "type": "Real",
    "default": "0.2",
    "required": false,
    "unit": "NoUnit",
    "desc": "Analog controller: Maximum allowed change in controller output signal from one time-step to the next. This restriction is used by the time-step control. If the change in output exceeds this value, OLGA will go back to the previous point in time and integrate with a shorter time-step. Digital control"
   },
   {
    "name": "MAXSETPOINT",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Maximum setpoint for secondary controller in cascade control loop."
   },
   {
    "name": "MAXSIGNAL",
    "type": "Real",
    "default": "1.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Maximum output signal."
   },
   {
    "name": "MINSETPOINT",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Minimum setpoint for secondary controller in cascade control loop."
   },
   {
    "name": "MINSIGNAL",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Minimum output signal."
   },
   {
    "name": "MODE",
    "type": "SymbolList",
    "default": "EXTERNALSETPOINT",
    "required": true,
    "unit": "NoUnit",
    "desc": "AUTOMATIC: The setpoint is defined on the controller. MANUAL: The controller output is given by key MANUALOUTPUT. EXTERNALSIGNAL: The controller output is given by the controller connected to the SIGNAL terminal. EXTERNALSETPOINT the setpoint is given by the controller connected to the SETPOINT term"
   },
   {
    "name": "NORMRANGE",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "For normalized controllers (used together with AMPLIFICATION). Indicates measuring range for input to controller."
   },
   {
    "name": "OPENINGTIME",
    "type": "Real",
    "default": "10.0",
    "required": false,
    "unit": "s",
    "desc": "Time required to change valve settings or compressor speed from minimum to maximum value."
   },
   {
    "name": "SAMPLEDT",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "s",
    "desc": "For use with EXTENDED CASCADE controller. Logging time interval for the primary controller variable."
   },
   {
    "name": "SAMPLETIME",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "s",
    "desc": "Time interval between each sampling of input. Activates digital controller option."
   },
   {
    "name": "STROKETIME",
    "type": "Real",
    "default": "10.0",
    "required": false,
    "unit": "s",
    "desc": "Stroke or actuator time. Time required to change valve settings or compressor speed from minimum to maximum value and vice versa."
   },
   {
    "name": "TIME",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "s",
    "desc": "Time series for the SETPOINT key."
   },
   {
    "name": "TIMESTEPCONTROL",
    "type": "Symbol",
    "default": "ON",
    "required": true,
    "unit": "NoUnit",
    "desc": "If TIMESTEPCONTROL=OFF the time step control is bypassed. If STROKETIME is less than DTMIN the time step control is also bypassed."
   },
   {
    "name": "VARIABLE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "ValueUnitPair",
    "desc": "List of variables to be printed. Units may be specified."
   },
   {
    "name": "VARIABLE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "ValueUnitPair",
    "desc": "List of variables to be printed. Units may be specified."
   },
   {
    "name": "VARIABLE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "ValueUnitPair",
    "desc": "List of variables to be printed. Units may be specified."
   }
  ]
 },
 "CaseLevel": {
  "olgaBlock": "CaseLevel",
  "cfBlock": "solve",
  "count": 308,
  "keywords": [
   {
    "name": "AGEGROUPID",
    "type": "IntegerList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Age group for plotting inhibitors variables with aging effect, e.g. Kinetic hydrate inhibitor (KHI)."
   },
   {
    "name": "ANGLEOFREPOSE",
    "type": "Real",
    "default": "30",
    "required": false,
    "unit": "degree",
    "desc": "Angle of repose for the particles (see User's manual)."
   },
   {
    "name": "APIGRAVITY",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "API gravity. API = 141.5/(oil specific gravity)131.5. Cannot be given if OILSPECIFICGRAVITY is given."
   },
   {
    "name": "APIGRAVITY",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "API gravity. API = 141.5/(oil specific gravity)131.5. Cannot be given if OILSPECIFICGRAVITY is given."
   },
   {
    "name": "AUTHOR",
    "type": "String",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Author of the input file."
   },
   {
    "name": "AWOELFLIN",
    "type": "Real",
    "default": "4.2",
    "required": false,
    "unit": "NoUnit",
    "desc": "Constant A in Woelflin viscosity correlation"
   },
   {
    "name": "BEDPOROSITY",
    "type": "Real",
    "default": "0.35",
    "required": false,
    "unit": "-",
    "desc": "Porosity of particle bed."
   },
   {
    "name": "BLOCKEDFLOWPATH",
    "type": "Symbol",
    "default": "TRUE",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identify blocked flowpaths (TRUE) or not (FALSE). Recommended setting is TRUE."
   },
   {
    "name": "BMFACTORS",
    "type": "RealList",
    "default": "",
    "required": true,
    "unit": "NoUnit",
    "desc": "Tuning coefficients for turbulence parameters"
   },
   {
    "name": "BUBBLEPRESS",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "Pa",
    "desc": "Bubble pressure at a given temperature."
   },
   {
    "name": "BUBBLETEMP",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "C",
    "desc": "The temperature corresponding to the bubble pressure."
   },
   {
    "name": "BUBBLEVOID",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "-",
    "desc": "Minimum void required behind a level tail and ahead of a level front at initiation time"
   },
   {
    "name": "BWOELFLIN",
    "type": "Real",
    "default": "2.5",
    "required": false,
    "unit": "NoUnit",
    "desc": "Constant B in Woelflin viscosity correlation"
   },
   {
    "name": "CFL",
    "type": "Symbol",
    "default": "ON",
    "required": true,
    "unit": "NoUnit",
    "desc": "The Courant-Friedrichs-Lewy (CFL) criterion based on the mass flow velocities and interfacial wave speeds."
   },
   {
    "name": "CFLFACTOR",
    "type": "Real",
    "default": "0.8",
    "required": false,
    "unit": "NoUnit",
    "desc": "Tuning factor for the CFL time-step criterion."
   },
   {
    "name": "CFLUML",
    "type": "Symbol",
    "default": "NEWTONIAN",
    "required": true,
    "unit": "NoUnit",
    "desc": "Type of complex fluid model of the liquid hydrocarbon phase."
   },
   {
    "name": "CFLUMW",
    "type": "Symbol",
    "default": "NEWTONIAN",
    "required": true,
    "unit": "NoUnit",
    "desc": "Type of complex fluid model of the water phase."
   },
   {
    "name": "CO2MOLEFRACTION",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "-",
    "desc": "Mole fraction of CO2 in gas at standard conditions. CO2MOLEFRACTION has to be less than 10%."
   },
   {
    "name": "COLUMNS",
    "type": "Integer",
    "default": "4",
    "required": false,
    "unit": "NoUnit",
    "desc": "Number of variable columns per page. Must not be greater than 6."
   },
   {
    "name": "COMPONENT",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Components to specify delay constants for (defined in feed file)."
   },
   {
    "name": "COMPONENT",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Components to specify delay constants for (defined in feed file)."
   },
   {
    "name": "COMPONENT",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Components to specify delay constants for (defined in feed file)."
   },
   {
    "name": "COMPONENT",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Components to specify delay constants for (defined in feed file)."
   },
   {
    "name": "COMPOSITIONAL",
    "type": "Symbol",
    "default": "OFF",
    "required": true,
    "unit": "NoUnit",
    "desc": "OFF: No compositional tracking, just use the fluid table.  ON: Enable compositional tracking. MEG/MEOH/ETOH: Use Inhibitor tracking with the given component. BLACKOIL: Use Black oil model. STEAMWATER-HC: Use steam model. SINGLE: Use single-component model"
   },
   {
    "name": "COMPOSITIONAL",
    "type": "Symbol",
    "default": "OFF",
    "required": true,
    "unit": "NoUnit",
    "desc": "OFF: No compositional tracking, just use the fluid table.  ON: Enable compositional tracking. MEG/MEOH/ETOH: Use Inhibitor tracking with the given component. BLACKOIL: Use Black oil model. STEAMWATER-HC: Use steam model. SINGLE: Use single-component model"
   },
   {
    "name": "COMPRESSORFILE",
    "type": "StringList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Name of COMPRESSOR file(s). The files can contain several compressors each."
   },
   {
    "name": "CONSFL",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Consistency factor for hydrocarbon liquid in the complex viscosity model."
   },
   {
    "name": "CONSFW",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Consistency factor for water phase in the complex viscosity model."
   },
   {
    "name": "CONSOLELOG",
    "type": "Symbol",
    "default": "OFF",
    "required": true,
    "unit": "NoUnit",
    "desc": "Turn on or off writing of console output to log file"
   },
   {
    "name": "COUPLINGLEVEL",
    "type": "Integer",
    "default": "2",
    "required": false,
    "unit": "NoUnit",
    "desc": "Size of the reservoir implicit region. Minimum value allowed=1, maximum=10. A large value can improve the numerical stability but will require more computational time than a smaller value. A typical value is between 1 and 5."
   },
   {
    "name": "CPIC",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Coefficients in equation for specific heat. Only for SINGLECOMPONENT=OTHER."
   },
   {
    "name": "CPULIMIT",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": ""
   },
   {
    "name": "CTDEBUG",
    "type": "Symbol",
    "default": "OFF",
    "required": true,
    "unit": "NoUnit",
    "desc": "Turn on or off the writing compositional tracking restart files"
   },
   {
    "name": "CTDEBUG_TIME",
    "type": "Real",
    "default": "0.0",
    "required": true,
    "unit": "s",
    "desc": "Time for starting to write compositional tracking debug file"
   },
   {
    "name": "CURVEDGEOMETRY",
    "type": "Symbol",
    "default": "NO",
    "required": true,
    "unit": "NoUnit",
    "desc": "Allow curved geometry. When turned ON the sum of segment lengths can differ from the pipe length."
   },
   {
    "name": "CVISL",
    "type": "Symbol",
    "default": "NEWTONIAN",
    "required": true,
    "unit": "NoUnit",
    "desc": "Type of complex viscosity model of the liquid hydrocarbon phase."
   },
   {
    "name": "CVISW",
    "type": "Symbol",
    "default": "NEWTONIAN",
    "required": true,
    "unit": "NoUnit",
    "desc": "Type of complex viscosity model of the water phase."
   },
   {
    "name": "D1EXUP",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "External upset of pipe/tubing."
   },
   {
    "name": "D2INUP",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Internal upset in annulus/tubing."
   },
   {
    "name": "DATE",
    "type": "String",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Date."
   },
   {
    "name": "DD1",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Inner diameter of annulus."
   },
   {
    "name": "DD2",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Outer diameter of annulus."
   },
   {
    "name": "DEBUG",
    "type": "Symbol",
    "default": "OFF",
    "required": true,
    "unit": "NoUnit",
    "desc": "Turn on or off printing of time step information to standard output. DEBUG = OFF reports only essential warnings. DEBUG = ON will report all informative messages and can slow down simulation significantly. DEBUG = LIMITED will be more silent about fluid table warnings and some informative messages, "
   },
   {
    "name": "DEBUGINFO",
    "type": "SymbolList",
    "default": "DEFAULT",
    "required": false,
    "unit": "NoUnit",
    "desc": "Select the information to print. The possible values refers to different sets of modules or functionality in OLGA. For example if SERVER is chosen, information related to the OLGA server functionality is printed. The default behaviour is to print any information except some information related to th"
   },
   {
    "name": "DELAYCONSTANT",
    "type": "Real",
    "default": "150",
    "required": false,
    "unit": "NoUnit",
    "desc": "Number of pipe diameters a slug needs to propagate before the next hydrodynamic slug is initiated."
   },
   {
    "name": "DENSITYLIMIT",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "kg/m3",
    "desc": "Used in the dense phase region. A fluid with a density higher than this limit is defined as a liquid and a fluid with lower density is identified as gas. If used, it should preferably be set equal to the fluid density at the critical point. If not used, internal routines will decide the phase (may c"
   },
   {
    "name": "DISPERSION",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "User Defined (UD) dispersion names."
   },
   {
    "name": "DISPERSION",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "User Defined (UD) dispersion names."
   },
   {
    "name": "DISPERSION",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "User Defined (UD) dispersion names."
   },
   {
    "name": "DISPERSION",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "User Defined (UD) dispersion names."
   },
   {
    "name": "DISPERSIONVISC",
    "type": "Symbol",
    "default": "ON",
    "required": true,
    "unit": "NoUnit",
    "desc": "ON: Dispersion viscosity calculated according to DISPMODEL settings. OFF: Viscosity volume weighting if WATERSLIP = OFF or CONSTANT. Viscosity from tables for continuous phase is used if WATERSLIP = ON."
   },
   {
    "name": "DISPMODEL",
    "type": "Symbol",
    "default": "PALRHODES",
    "required": true,
    "unit": "NoUnit",
    "desc": "Specify which model to be used to calculate the dispersion viscosity (DISPERSIONVISC=ON)."
   },
   {
    "name": "DPFACT",
    "type": "Real",
    "default": "1.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Tuning coefficient for slug front pressure drop (with and without SLUGTRACKING). Has no effect for a large value of SLUGLENGTH when not SLUGTRACKING."
   },
   {
    "name": "DPONSET",
    "type": "Real",
    "default": "1.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Tuning coefficient for onset of slug front pressure drop (with and without SLUGTRACKING). The slug front pressure drop is set to 0 when the film velocity in the slug bubble region is larger than a certain critical velocity which can be tuned."
   },
   {
    "name": "DRILLING",
    "type": "Symbol",
    "default": "OFF",
    "required": true,
    "unit": "NoUnit",
    "desc": "Set it to ON for simulation drilling process"
   },
   {
    "name": "DTOUT",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "s",
    "desc": "Time interval(s) between subsequent printings of output. The time interval is changed at the times specified in TIME. If TIME is not specified or only contains one value, only one value must be given for DTOUT. This value is used throughout the entire simulation."
   },
   {
    "name": "DTPLOT",
    "type": "Real",
    "default": "0",
    "required": false,
    "unit": "s",
    "desc": "Interval for update of server data."
   },
   {
    "name": "DTPLOT",
    "type": "Real",
    "default": "0",
    "required": false,
    "unit": "s",
    "desc": "Interval for update of server data."
   },
   {
    "name": "DTPLOT",
    "type": "Real",
    "default": "0",
    "required": false,
    "unit": "s",
    "desc": "Interval for update of server data."
   },
   {
    "name": "DTPLOT",
    "type": "Real",
    "default": "0",
    "required": false,
    "unit": "s",
    "desc": "Interval for update of server data."
   },
   {
    "name": "DTPLOT",
    "type": "Real",
    "default": "0",
    "required": false,
    "unit": "s",
    "desc": "Interval for update of server data."
   },
   {
    "name": "DTPLOT",
    "type": "Real",
    "default": "0",
    "required": false,
    "unit": "s",
    "desc": "Interval for update of server data."
   },
   {
    "name": "DTSTART",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "s",
    "desc": "Initial time-step."
   },
   {
    "name": "DTTIME",
    "type": "RealList",
    "default": "0.0",
    "required": false,
    "unit": "s",
    "desc": "Points in time when the plot interval is changed."
   },
   {
    "name": "DTWRITE",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "s",
    "desc": "Define the time interval at which to write restart data to file."
   },
   {
    "name": "DTWRITE",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "s",
    "desc": "Define the time interval at which to write restart data to file."
   },
   {
    "name": "ECLIPSEFILE",
    "type": "String",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Name of ECLIPSE input file"
   },
   {
    "name": "ELASTICWALLS",
    "type": "Symbol",
    "default": "OFF",
    "required": true,
    "unit": "NoUnit",
    "desc": "Turn on or off the use of the effect of expanding/contracting walls."
   },
   {
    "name": "EMAX",
    "type": "Real",
    "default": "1.0",
    "required": false,
    "unit": "-",
    "desc": "Maximum fraction of water dispersed for FWLOW < WC < INVERSIONWATERFRAC"
   },
   {
    "name": "ENABLED",
    "type": "Symbol",
    "default": "ON",
    "required": true,
    "unit": "NoUnit",
    "desc": "If set to ON, the OLGA engine uses a scheduler for controlling attached submodels. If set to OFF, the scheduler is still present, but it will not be active."
   },
   {
    "name": "ENDCONTROLLER",
    "type": "Symbol",
    "default": "",
    "required": true,
    "unit": "NoUnit",
    "desc": "Label of the controller determining conditional termination of the simulation. Note that the simulation stops when the signal equals 0 (zero)."
   },
   {
    "name": "ENDTIME",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "s",
    "desc": "Simulation end time."
   },
   {
    "name": "ENDTIME",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "s",
    "desc": "Simulation end time."
   },
   {
    "name": "ENERGY",
    "type": "Symbol",
    "default": "OFF",
    "required": true,
    "unit": "NoUnit",
    "desc": "Time-step control based on change in energy from one time step to the next."
   },
   {
    "name": "ENERGYFACTOR",
    "type": "Real",
    "default": "0.05",
    "required": false,
    "unit": "NoUnit",
    "desc": "Tuning factor for energy change time-step criterion."
   },
   {
    "name": "ENTRAINMENTFACTOR",
    "type": "Real",
    "default": "1.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Scaling factor for water entrainment rate from bulk to droplets"
   },
   {
    "name": "ESPDBFILE",
    "type": "String",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Name of ESP (Electric Submersible Pump) database file. One file can contain multiple pumps."
   },
   {
    "name": "EVENTFILE",
    "type": "String",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "File with previously recorded events to play back."
   },
   {
    "name": "EXPOSE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "NoUnit",
    "desc": "States which keys should be made available as input variables on the OPC server."
   },
   {
    "name": "EXPOSE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "NoUnit",
    "desc": "States which keys should be made available as input variables on the OPC server."
   },
   {
    "name": "FANNFILE",
    "type": "StringList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Name of the file containing Fann readings."
   },
   {
    "name": "FEEDFILE",
    "type": "String",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Name of FEED file (used by Compositional Tracking). Select a file with extension .mfl for the Multiflash PVT package. Note that only one file may be specified."
   },
   {
    "name": "FILE",
    "type": "String",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "The name of the restart file from which to restart the simulation."
   },
   {
    "name": "FLASHFORMULATION",
    "type": "Symbol",
    "default": "PT",
    "required": true,
    "unit": "NoUnit",
    "desc": "Specifies the dependent variables used in the PVT description. Possible values are PT (phase fractions and fluid properties given as function of pressure and temperature) or PH (phase fractions and fluid properties given as function of pressure and enthalpy)."
   },
   {
    "name": "FLASHFORMULATION",
    "type": "Symbol",
    "default": "PT",
    "required": true,
    "unit": "NoUnit",
    "desc": "Specifies the dependent variables used in the PVT description. Possible values are PT (phase fractions and fluid properties given as function of pressure and temperature) or PH (phase fractions and fluid properties given as function of pressure and enthalpy)."
   },
   {
    "name": "FLASHMODEL",
    "type": "Symbol",
    "default": "WATER",
    "required": true,
    "unit": "NoUnit",
    "desc": "Mass transfer model. WATER: Mass transfer between gas-oil and gas-water. HYDROCARBON: Only mass transfer between gas-oil."
   },
   {
    "name": "FLASHTYPE",
    "type": "Symbol",
    "default": "<default>",
    "required": true,
    "unit": "NoUnit",
    "desc": "Algorithm used in  PT flash calculations (selecting FLASHFORMULATION=PT). TWOPHASE is <default> if no aqueous components are part of the feed file. SIMPLETHREEPHASE is <default> if there is at least one aqueous component in the feed file. FULLTHREPHASE is <default> if there are salt-components in th"
   },
   {
    "name": "FLOWLAYER",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Flowing layers"
   },
   {
    "name": "FLOWLAYER",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Flowing layers"
   },
   {
    "name": "FLOWLAYER",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Flowing layers"
   },
   {
    "name": "FLOWLAYER",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Flowing layers"
   },
   {
    "name": "FLOWMODEL",
    "type": "Symbol",
    "default": "OLGAHD",
    "required": true,
    "unit": "NoUnit",
    "desc": "The type of flow model to use for dynamic flow."
   },
   {
    "name": "FULL",
    "type": "Symbol",
    "default": "NO",
    "required": true,
    "unit": "NoUnit",
    "desc": "Whether or not to use power exponent/yield stress as function of P and T from the fluid property file in a complex fluid model."
   },
   {
    "name": "FWLOW",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "-",
    "desc": "Critical water fraction above which the fraction of the water dispersed into oil < EMAX"
   },
   {
    "name": "GASCOMPONENT",
    "type": "Symbol",
    "default": "",
    "required": true,
    "unit": "NoUnit",
    "desc": "Component for gas phase properties in sections with only water."
   },
   {
    "name": "GASCOMPONENT",
    "type": "Symbol",
    "default": "",
    "required": true,
    "unit": "NoUnit",
    "desc": "Component for gas phase properties in sections with only water."
   },
   {
    "name": "GASDIFFUSIVITY",
    "type": "Real",
    "default": "1",
    "required": false,
    "unit": "NoUnit",
    "desc": "Gas diffusivity tuning coefficient."
   },
   {
    "name": "GASENTRAINMENT",
    "type": "Symbol",
    "default": "VOIDINSLUG",
    "required": true,
    "unit": "NoUnit",
    "desc": "Gas entrainment into slug from bubble for breaking/level front in slug tracking. NYDAL: Nydal correlation for entrainment. VOIDINSLUG: Entrainment based on correlation for void in slug."
   },
   {
    "name": "GASSPECIFICGRAVITY",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Gas specific gravity (gas density/air density). GASSPECIFICGRAVITY has to be larger than 0.5 (0.55 is pure methane)."
   },
   {
    "name": "GASSPECIFICGRAVITY",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Gas specific gravity (gas density/air density). GASSPECIFICGRAVITY has to be larger than 0.5 (0.55 is pure methane)."
   },
   {
    "name": "GEOMETRY",
    "type": "Symbol",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Geometry label to where the tool-joint is located."
   },
   {
    "name": "GLOBAL",
    "type": "Symbol",
    "default": "GLOBAL",
    "required": true,
    "unit": "NoUnit",
    "desc": "Hidden key to determine if the keyword has global scope."
   },
   {
    "name": "GLR",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "Sm3/Sm3",
    "desc": "Gas/liquid ratio. Alternative to GOR."
   },
   {
    "name": "GOR",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "Sm3/Sm3",
    "desc": "Gas/oil ratio. The GOR should not be larger than 1000 Sm3/Sm3."
   },
   {
    "name": "GOR",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "Sm3/Sm3",
    "desc": "Gas/oil ratio. The GOR should not be larger than 1000 Sm3/Sm3."
   },
   {
    "name": "GORMODEL",
    "type": "Symbol",
    "default": "LASATER",
    "required": false,
    "unit": "NoUnit",
    "desc": "Correlation used to calculate the gas/oil ratio."
   },
   {
    "name": "GRADPRESSURE",
    "type": "Symbol",
    "default": "OFF",
    "required": true,
    "unit": "NoUnit",
    "desc": "Time-step control based on the first-order derivative of pressure w.r.t. time."
   },
   {
    "name": "H2SMOLEFRACTION",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "-",
    "desc": "Mole fraction of H2S in gas at standard conditions. H2SMOLEFRACTION has to be less than 10%."
   },
   {
    "name": "HYDRODYNAMIC",
    "type": "Symbol",
    "default": "OFF",
    "required": true,
    "unit": "NoUnit",
    "desc": "Option for initiating hydrodynamic slugs."
   },
   {
    "name": "HYDSLUG",
    "type": "Symbol",
    "default": "ON",
    "required": true,
    "unit": "NoUnit",
    "desc": "This key (HYDSLUG) makes it possible to turn off the distributed flow regimes (hydrodynamic slug  flow and dispersed bubble flow). HYDSLUG OFF  will enforce stratified or annular flow (both including  liquid droplets)."
   },
   {
    "name": "HYKPID",
    "type": "Integer",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Array element index of HYKPLIST."
   },
   {
    "name": "HYKPID",
    "type": "Integer",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Array element index of HYKPLIST."
   },
   {
    "name": "INCLUDEDEVENTS",
    "type": "Symbol",
    "default": "ALL",
    "required": true,
    "unit": "NoUnit",
    "desc": "Set up the events to play back. Default is to play back ALL events logged in the input file. If USERINPUT is chosen, only user-initiated changes on the OPC server is played back. If SCHEDULERINPUT is chosen, only input from the OLGA scheduler is played back."
   },
   {
    "name": "INFO",
    "type": "String",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "General information about the case."
   },
   {
    "name": "INITBUBBLEVOIDS",
    "type": "RealList",
    "default": "1",
    "required": false,
    "unit": "-",
    "desc": "Void fractions in the slug bubbles."
   },
   {
    "name": "INITENDTIMES",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "s",
    "desc": "End times for slug generation."
   },
   {
    "name": "INITFREQUENCY",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "1/s",
    "desc": "The minimum distance between two consecutive slugs is defined as (bubble vel./INITFREQUENCY). If INITFREQUENCY is not given the minimum distance between two consecutive slugs is set to 10 pipe diameters."
   },
   {
    "name": "INITLENGTH",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Maximum initial length of hydrodynamic slugs in number of pipe diameters."
   },
   {
    "name": "INITPERIODS",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "s",
    "desc": "Time interval between initiations of consecutive slugs."
   },
   {
    "name": "INITPOSITIONS",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Labels of section boundaries where slug generation zones are located."
   },
   {
    "name": "INITSLUGVOIDS",
    "type": "RealList",
    "default": "0.0",
    "required": false,
    "unit": "-",
    "desc": "Void fraction in the liquid slug."
   },
   {
    "name": "INITSTARTTIMES",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "s",
    "desc": "Start times for slug generation."
   },
   {
    "name": "INITTIME",
    "type": "String",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Initital time offset for simulation. The string must be formatted as \"YYYY-MM-DD hh:mm:ss\"."
   },
   {
    "name": "INITZONELENGTHS",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "The length of zones where slugs are to be generated."
   },
   {
    "name": "INVERSIONWATERFRAC",
    "type": "Real",
    "default": "0.5",
    "required": false,
    "unit": "-",
    "desc": "Flowing water volume fraction at inversion point."
   },
   {
    "name": "KB",
    "type": "Real",
    "default": "1",
    "required": false,
    "unit": "NoUnit",
    "desc": "Tuning parameter for birth rate model. The slug birth probability is proportional to KB."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "LAYER",
    "type": "IntegerList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Wall layer numbers for plotting of wall temperatures. Layer no. 1 is the innermost one."
   },
   {
    "name": "LEVEL",
    "type": "Symbol",
    "default": "OFF",
    "required": true,
    "unit": "NoUnit",
    "desc": "Option for detecting and initiating level slugs."
   },
   {
    "name": "LGR",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "Sm3/Sm3",
    "desc": "Liquid/gas ratio. Alternative to GLR (to be used for gas feeds)."
   },
   {
    "name": "LJOINT",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Distance between upsets."
   },
   {
    "name": "LUPSET",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Length of upset."
   },
   {
    "name": "MAJORTIMESTEP",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "s",
    "desc": "The initial synchronization interval for the attached submodels.  This also represent the initial time increment for the external clocks in the attached submodels. Typically the value of MAJORTIMESTEP should be larger than the time steps of the submodels. A suggested initial value is 10 seconds."
   },
   {
    "name": "MASS",
    "type": "Symbol",
    "default": "OFF",
    "required": true,
    "unit": "NoUnit",
    "desc": "Time-step control based on change in mass from one time step to the next."
   },
   {
    "name": "MASSEQSCHEME",
    "type": "Symbol",
    "default": "1STORDER",
    "required": true,
    "unit": "NoUnit",
    "desc": "Discretization scheme used for solving the mass equations."
   },
   {
    "name": "MASSFACTOR",
    "type": "Real",
    "default": "0.05",
    "required": false,
    "unit": "NoUnit",
    "desc": "Tuning factor for mass change time-step criterion."
   },
   {
    "name": "MASSFRACTION",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Mass fractions of the components of the feed."
   },
   {
    "name": "MAXDT",
    "type": "RealList",
    "default": "1.0",
    "required": false,
    "unit": "s",
    "desc": "Largest time-step allowed."
   },
   {
    "name": "MAXLAGFACT",
    "type": "Real",
    "default": "0.3",
    "required": false,
    "unit": "NoUnit",
    "desc": "Maximum lagging factor (see LAGFACT output variable) to allow before the output variable LAGIND is set to 1."
   },
   {
    "name": "MAXNOSLUGS",
    "type": "Integer",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Max number of slugs allowed in the system, if not given there are no restrictions."
   },
   {
    "name": "MAXPRESSURE",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "Pa",
    "desc": "Maximum pressure for PVT table generated."
   },
   {
    "name": "MAXRESFLOWITER",
    "type": "Integer",
    "default": "3",
    "required": false,
    "unit": "NoUnit",
    "desc": "Maximum number of iterations on flow between reservoir and wellbore. Minimum value allowed=1, maximum=10."
   },
   {
    "name": "MAXTEMPERATURE",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "C",
    "desc": "Maximum temperature for PVT table generated."
   },
   {
    "name": "MAXTIME",
    "type": "RealList",
    "default": "0.0",
    "required": false,
    "unit": "s",
    "desc": "Timetable for changing MAXDT."
   },
   {
    "name": "MINDT",
    "type": "RealList",
    "default": "0.001",
    "required": false,
    "unit": "s",
    "desc": "Smallest time-step allowed."
   },
   {
    "name": "MINPRESSURE",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "Pa",
    "desc": "Minimum pressure for PVT table generated."
   },
   {
    "name": "MINTEMPERATURE",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "C",
    "desc": "Minimum temperature for PVT table generated."
   },
   {
    "name": "MINTIME",
    "type": "RealList",
    "default": "0.0",
    "required": false,
    "unit": "s",
    "desc": "Timetable for changing MINDT."
   },
   {
    "name": "MODELNAME",
    "type": "String",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "The model or submodel name."
   },
   {
    "name": "MODULENAME",
    "type": "String",
    "default": "Sim",
    "required": false,
    "unit": "NoUnit",
    "desc": "OLGA namespace name. This is the name of the total model. All submodels are logically attached beneath this name. OPC-wise this means the naming hierarchy is: SERVERNAME.MODULENAME.MODELNAME.*"
   },
   {
    "name": "MOLEFRACTION",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Mole fractions of the components of the feed."
   },
   {
    "name": "MW",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "g/mol",
    "desc": "Molecular weight. Only for SINGLECOMPONENT=OTHER."
   },
   {
    "name": "N2MOLEFRACTION",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "-",
    "desc": "Mole fraction of N2 in gas at standard conditions. N2MOLEFRACTION has to be less than 10%."
   },
   {
    "name": "NOSLIP",
    "type": "Symbol",
    "default": "OFF",
    "required": true,
    "unit": "NoUnit",
    "desc": "OFF: Slip between phases is calculated (recommended). ON: Should only be used for sensitivity simulations. The gas and liquid (oil and water) is treated as one single homogenized phase in the pressure drop and momentum calculations. The other calculations, mass conservation, mass transfer, etc, will"
   },
   {
    "name": "NPLOT",
    "type": "IntegerList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Number of data points. A list of NPLOT values refers to the time points given in TIME, i.e., the sample period will be DTIME/NPLOT."
   },
   {
    "name": "NPLOT",
    "type": "IntegerList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Number of data points. A list of NPLOT values refers to the time points given in TIME, i.e., the sample period will be DTIME/NPLOT."
   },
   {
    "name": "NSIMINFO",
    "type": "Real",
    "default": "-1",
    "required": false,
    "unit": "NoUnit",
    "desc": "Number of times to print simulation progress information to standard output. Set -1 to use default settings. These depend on the values set for the OPTIONS.DEBUG key."
   },
   {
    "name": "OGR",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "Sm3/Sm3",
    "desc": "Oil/gas ratio. Alternative to GOR (to be used for gas feeds)."
   },
   {
    "name": "OILCOMPONENT",
    "type": "Symbol",
    "default": "",
    "required": true,
    "unit": "NoUnit",
    "desc": "Component for oil phase properties in sections with only water."
   },
   {
    "name": "OILCOMPONENT",
    "type": "Symbol",
    "default": "",
    "required": true,
    "unit": "NoUnit",
    "desc": "Component for oil phase properties in sections with only water."
   },
   {
    "name": "OILDIFFUSIVITY",
    "type": "Real",
    "default": "1",
    "required": false,
    "unit": "NoUnit",
    "desc": "Oil diffusivity tuning coefficient."
   },
   {
    "name": "OILSPECIFICGRAVITY",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Oil specific gravity (oil density/water density). Cannot be given if APIGRAVITY is given."
   },
   {
    "name": "OILSPECIFICGRAVITY",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Oil specific gravity (oil density/water density). Cannot be given if APIGRAVITY is given."
   },
   {
    "name": "OILVISC",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "N-s/m2",
    "desc": "Measured oil viscosity at a given pressure and temperature."
   },
   {
    "name": "OILVISC-TUNING",
    "type": "Symbol",
    "default": "OFF",
    "required": false,
    "unit": "NoUnit",
    "desc": "Enable tuning of oil viscosity."
   },
   {
    "name": "OMEGA",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Accentric factor. Only for SINGLECOMPONENT=OTHER."
   },
   {
    "name": "OPCSERVER",
    "type": "Symbol",
    "default": "ON",
    "required": true,
    "unit": "NoUnit",
    "desc": "Turns on or off the OPC server. If set to OFF, only the OLGA namespace is set up. OPC clients will not be able to connect."
   },
   {
    "name": "PARTICLEFLOW",
    "type": "Symbol",
    "default": "NO",
    "required": true,
    "unit": "NoUnit",
    "desc": "SIMPLE:  Simulate flow of suspended particles. ADVANCED: Simulate particle transport including entrainment and deposition effects."
   },
   {
    "name": "PARTICLEMODEL",
    "type": "Symbol",
    "default": "DEFAULT",
    "required": false,
    "unit": "NoUnit",
    "desc": "The particle transport model to use. Only models from enabled extensions can be selected. If not given or no extensions are installed, the internal ADVANCED model is used."
   },
   {
    "name": "PAUSE",
    "type": "Symbol",
    "default": "OFF",
    "required": true,
    "unit": "NoUnit",
    "desc": "Pause simulation when set to ON, 1 or TRUE. Continue simulation when set to OFF, 0 or FALSE"
   },
   {
    "name": "PC",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "Pa",
    "desc": "Critical pressure. Only for SINGLECOMPONENT=OTHER."
   },
   {
    "name": "PHASE",
    "type": "Symbol",
    "default": "THREE",
    "required": true,
    "unit": "NoUnit",
    "desc": "Define the number of phases to be simulated. In OLGA 6 the only option is THREE."
   },
   {
    "name": "PHASE",
    "type": "Symbol",
    "default": "THREE",
    "required": true,
    "unit": "NoUnit",
    "desc": "Define the number of phases to be simulated. In OLGA 6 the only option is THREE."
   },
   {
    "name": "PHASE",
    "type": "Symbol",
    "default": "THREE",
    "required": true,
    "unit": "NoUnit",
    "desc": "Define the number of phases to be simulated. In OLGA 6 the only option is THREE."
   },
   {
    "name": "PHASE",
    "type": "Symbol",
    "default": "THREE",
    "required": true,
    "unit": "NoUnit",
    "desc": "Define the number of phases to be simulated. In OLGA 6 the only option is THREE."
   },
   {
    "name": "PHASE",
    "type": "Symbol",
    "default": "THREE",
    "required": true,
    "unit": "NoUnit",
    "desc": "Define the number of phases to be simulated. In OLGA 6 the only option is THREE."
   },
   {
    "name": "PHI100",
    "type": "Real",
    "default": "0.765",
    "required": false,
    "unit": "-",
    "desc": "Dispersed phase volume fraction when the relative viscosity (ratio between the viscosity of the emulsion and the viscosity of the continuous phase) is 100."
   },
   {
    "name": "PHIREL",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "-",
    "desc": "Dispersed phase volume fraction given the relative viscosity (VISCREL). Used if DISPMODEL=EXPERIMENT."
   },
   {
    "name": "PIPE",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Label of pipe(s) for which the wall roughness shall be adjusted."
   },
   {
    "name": "PLASTL",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "N-s/m2",
    "desc": "Hydrocarbon liquid plastic viscosity, used in the complex viscosity model."
   },
   {
    "name": "PLASTW",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "N-s/m2",
    "desc": "Water plastic viscosity used in the complex viscosity model."
   },
   {
    "name": "PLAYBACKMODE",
    "type": "Symbol",
    "default": "SIMULATOR",
    "required": true,
    "unit": "NoUnit",
    "desc": "Chooses the mode to run OLGA in when playing back previously recorded events. SIMULATOR: The simulation is running as defined by other settings in the case file (like SERVEROPTIONS SIMULATORMODE) and the playback events are added as additional input when the simulation time catches up to the time re"
   },
   {
    "name": "PLAYEVENTS",
    "type": "Symbol",
    "default": "OFF",
    "required": true,
    "unit": "NoUnit",
    "desc": "Enables or disables the playback functionality"
   },
   {
    "name": "PLUGINDLL",
    "type": "String",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Name of PlugIn dll, used to calculate flashing, entrainment/deposition and PVT properties."
   },
   {
    "name": "PLUGINMODEL",
    "type": "String",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "The plug-in model to use. Will be sent to the plug-in."
   },
   {
    "name": "POSTOLGAFORMAT",
    "type": "Symbol",
    "default": "FALSE",
    "required": true,
    "unit": "NoUnit",
    "desc": "TRUE: Trend plot file is given in a format read by PostOLGA and the OLGA 2000 GUI. FALSE: Trend data is presented in columns."
   },
   {
    "name": "POWEXPL",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Exponent for hydrocarbon liquid phase model, used in both the complex viscosity and complex fluid model."
   },
   {
    "name": "POWEXPW",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Exponent for water phase model, used in both the complex viscosity and complex fluid model."
   },
   {
    "name": "PREFACTOR",
    "type": "Real",
    "default": "0.8",
    "required": false,
    "unit": "NoUnit",
    "desc": "Tuning factor for pressure time-step criterion."
   },
   {
    "name": "PRESSURE",
    "type": "Symbol",
    "default": "OFF",
    "required": true,
    "unit": "NoUnit",
    "desc": "Time-step control based on the second-order derivative of pressure w.r.t. time."
   },
   {
    "name": "PROJECT",
    "type": "String",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Project name."
   },
   {
    "name": "PUMPFILE",
    "type": "StringList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Name of PUMP file(s). Each file can contain only one pump."
   },
   {
    "name": "PVTFILE",
    "type": "StringList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Name of the file(s) containing fluid properties."
   },
   {
    "name": "PVTPACKAGE",
    "type": "Symbol",
    "default": "MULTIFLASH",
    "required": true,
    "unit": "NoUnit",
    "desc": "The PVT package used in Compositional Tracking simulations. Currently the Multiflash package from Infochem is available."
   },
   {
    "name": "RANDOMSEED",
    "type": "Integer",
    "default": "1",
    "required": false,
    "unit": "NoUnit",
    "desc": "Random number generator seed used for slug initiation using the birth rate method."
   },
   {
    "name": "READ",
    "type": "Symbol",
    "default": "OFF",
    "required": true,
    "unit": "NoUnit",
    "desc": "ON: Enable reading of the  file and applying data to the simulation. OFF: No data file will be applied to the simulation."
   },
   {
    "name": "READFILE",
    "type": "Symbol",
    "default": "OFF",
    "required": true,
    "unit": "NoUnit",
    "desc": "ON: Enable reading of the restart file. OFF: Restart is disabled."
   },
   {
    "name": "READFILE",
    "type": "Symbol",
    "default": "OFF",
    "required": true,
    "unit": "NoUnit",
    "desc": "ON: Enable reading of the restart file. OFF: Restart is disabled."
   },
   {
    "name": "READTIME",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "s",
    "desc": "Time from previous simulation where the state is read for the restart of the current simulation. Only one time point is allowed. Note that the MAXDT value is added to the READTIME value to account for any restart point written at a timestep which not exactly matches the given READTIME."
   },
   {
    "name": "RECORDEVENTS",
    "type": "Symbol",
    "default": "OFF",
    "required": true,
    "unit": "NoUnit",
    "desc": "Turns on or off logging of external inputs to the simulator. Must be ON or USERINPUTONLY if later playback for reproducibility of simulation results should be possible. OFF: Nothing is logged. USERINPUTONLY: External user input is logged (excluding input from an OLGA scheduler). ON: All external inp"
   },
   {
    "name": "RECOVERYMODE",
    "type": "Symbol",
    "default": "OFF",
    "required": true,
    "unit": "NoUnit",
    "desc": "Enables/disables recovery mode for Compositional Tracking. If recovery mode is set to ON, OLGA attempts recovery if the calculation of flash does not converge, by making a simpler flash calculation (if possible)."
   },
   {
    "name": "RESERVOIRMODEL",
    "type": "Symbol",
    "default": "ROCX",
    "required": true,
    "unit": "NoUnit",
    "desc": "The model to use for the near well reservoir calculation"
   },
   {
    "name": "RESOLUTION",
    "type": "Real",
    "default": "0.02",
    "required": false,
    "unit": "s",
    "desc": "The timeout the scheduler is set to operate with. When no data is received from submodels this is the timeout period used between forced recomputations of scheduler output variables."
   },
   {
    "name": "RESTOREEXPOSED",
    "type": "Symbol",
    "default": "OFF",
    "required": true,
    "unit": "NoUnit",
    "desc": "Restart restore policy for exposed values. OFF: Default behaviour, no exposed values from the previous simulation are applied to this case. ON: Apply exposed values from the previous simulation to this case, if the corresponding key value in the case is unchanged. This setting can not be turned OFF "
   },
   {
    "name": "RESTOREPOLICY",
    "type": "SymbolList",
    "default": "RESTOREALL",
    "required": true,
    "unit": "NoUnit",
    "desc": "Restart restore policy. RESTOREALL: The time variables and the simulation speed are read from the restart file and applied to the case when doing a restart. USESTARTTIME: The value given in INTEGRATION.STARTTIME is used (or zero if not given) as the new simulation time after loading the restart. IGN"
   },
   {
    "name": "RHEOLOGY",
    "type": "Symbol",
    "default": "OFF",
    "required": true,
    "unit": "NoUnit",
    "desc": "Time-step control based on change in viscosity from one time step to the next."
   },
   {
    "name": "RHEOLOGYFACTOR",
    "type": "Real",
    "default": "0.5",
    "required": false,
    "unit": "NoUnit",
    "desc": "Tuning factor for viscosity change time-step criterion."
   },
   {
    "name": "RHEOLOGYFILE",
    "type": "StringList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Name of the file containing the rheology table."
   },
   {
    "name": "RSGO_BP-TUNING",
    "type": "Symbol",
    "default": "OFF",
    "required": false,
    "unit": "NoUnit",
    "desc": "Activate this key to tune relevant parameters in the selected blackoil correlation to match given GOR at standard conditions and given bubble point. (I.e. BUBBLEPRESS and corresponding temperature BUBBLETEMP.)"
   },
   {
    "name": "RUNTIMESTEPAGAIN",
    "type": "Symbol",
    "default": "TRUE",
    "required": false,
    "unit": "NoUnit",
    "desc": "Select whether or not to recompute the time-step if the first-stage solution is unsatisfactory."
   },
   {
    "name": "SERVERNAME",
    "type": "String",
    "default": "OLGAOPCServer",
    "required": false,
    "unit": "NoUnit",
    "desc": "The OPC server name. The server name should be a single word, with no spaces (' ') or dots ('.')."
   },
   {
    "name": "SIMULATIONPOLICY",
    "type": "Symbol",
    "default": "PARALLEL",
    "required": true,
    "unit": "NoUnit",
    "desc": "THIS KEY SHOULD BE HIDDEN! Simulation policy for the scheduler. The default is to run submodels in parallel. In sequential mode only the most lagging submodel is run, until it catches up with the other submodels. Sequential single step mode takes addtitional steps to make sure that the data exchange"
   },
   {
    "name": "SIMULATIONSPEED",
    "type": "Real",
    "default": "0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Simulation speed relative to real-time. Zero means simulate at highest possible speed. Any other positive number means that the simulator will slow down the simulation so it matches the factor given relative to real time."
   },
   {
    "name": "SIMULATORCLOCK",
    "type": "Symbol",
    "default": "INTERNAL",
    "required": true,
    "unit": "NoUnit",
    "desc": "Simulator mode. INTERNAL means the scheduler operates as the master clock and locks all connected submodels to its own internal clock. EXTERNAL means that the scheduler follows a clock operated externally and will wait whenever it catches up with the external clock."
   },
   {
    "name": "SIMULATORMODE",
    "type": "Symbol",
    "default": "SIMULATOR",
    "required": true,
    "unit": "NoUnit",
    "desc": "Simulator mode. 'Simulator' means a free-running simulator operating on its own. 'External' means that the simulator will try to keep synchronized with the ticking of the external clock - it will halt the execution when it catches up with the external clock and start execution again when the externa"
   },
   {
    "name": "SLUGFLOWMODEL",
    "type": "Symbol",
    "default": "OLGA",
    "required": true,
    "unit": "NoUnit",
    "desc": "The type of flow model to use for steady slug flow."
   },
   {
    "name": "SLUGFREQCONST",
    "type": "Real",
    "default": "1",
    "required": false,
    "unit": "NoUnit",
    "desc": "Tuning multiplier for models regulating slug initiation frequency and slug growth. Higher factor increases initiation frequency and favors shorter slugs."
   },
   {
    "name": "SLUGLENGTH",
    "type": "Real",
    "default": "1e+09",
    "required": false,
    "unit": "NoUnit",
    "desc": "Slug length (number of diameters) in slug front pressure drop correlation for unit cell model (ignored for SLUGTRACKING).dP/dz is inversly proporsional to SLUGLENGHT."
   },
   {
    "name": "SLUGLENGTHCONST",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Tuning multiplier for length scale in model for slug tail velocity dependence on slug length. Higher factor favors longer slugs. Overrides effect of SLUGFREQCONST on length."
   },
   {
    "name": "SLUGTRACKINGMODEL",
    "type": "Symbol",
    "default": "OLGA2015",
    "required": true,
    "unit": "NoUnit",
    "desc": "The type of slugtracking model to use for hydrodynamic slug initiation and slug evolution."
   },
   {
    "name": "SLUGVOID",
    "type": "Symbol",
    "default": "SINTEF",
    "required": true,
    "unit": "NoUnit",
    "desc": "Select correlations for determining gas volume fraction in liquid slugs."
   },
   {
    "name": "SLUGVOID",
    "type": "Symbol",
    "default": "SINTEF",
    "required": true,
    "unit": "NoUnit",
    "desc": "Select correlations for determining gas volume fraction in liquid slugs."
   },
   {
    "name": "SOUND_CFL",
    "type": "Symbol",
    "default": "OFF",
    "required": true,
    "unit": "NoUnit",
    "desc": "Time-step control based on the speed of pressure waves."
   },
   {
    "name": "SSCONV",
    "type": "Symbol",
    "default": "ON",
    "required": true,
    "unit": "NoUnit",
    "desc": "Include the convection term in the SS preprocessor"
   },
   {
    "name": "SSFLOWMODEL",
    "type": "Symbol",
    "default": "DEFAULT",
    "required": true,
    "unit": "NoUnit",
    "desc": "The flow model to use for the steady-state preprocessor. Only models from enabled extensions can be selected. If not given or no extensions are installed, the model specified in FLOWMODEL is used."
   },
   {
    "name": "SSILG",
    "type": "Symbol",
    "default": "ON",
    "required": true,
    "unit": "NoUnit",
    "desc": "Include the interfacial level gradient (ILG) term in the SS preprocessor"
   },
   {
    "name": "STARTTIME",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "s",
    "desc": "Simulation start time."
   },
   {
    "name": "STARTTIME",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "s",
    "desc": "Simulation start time."
   },
   {
    "name": "STARTUPSTATE",
    "type": "Symbol",
    "default": "RUNNING",
    "required": true,
    "unit": "NoUnit",
    "desc": "The startup state for the scheduler. If set to PAUSED, all scheduler controlled modules will be paused initially."
   },
   {
    "name": "STEADYSTATE",
    "type": "Symbol",
    "default": "ON",
    "required": true,
    "unit": "NoUnit",
    "desc": "Turns off the initial value (steady state) pre-processor or only turn off the temperature calculation in the pre-processor."
   },
   {
    "name": "STOPATENDTIME",
    "type": "Symbol",
    "default": "OFF",
    "required": true,
    "unit": "NoUnit",
    "desc": "Specify if the server should follow the ENDTIME setting on the INTEGRATION keyword. Default is OFF which means that the server case will continue running until explicitly stopped."
   },
   {
    "name": "SUBGRIDCHECK",
    "type": "Symbol",
    "default": "OFF",
    "required": true,
    "unit": "NoUnit",
    "desc": "Check consistency of subgrid of slugs and pigs"
   },
   {
    "name": "SUBMODELTIMEOUT",
    "type": "Real",
    "default": "60",
    "required": false,
    "unit": "s",
    "desc": "The time for the scheduler to wait for submodels to start."
   },
   {
    "name": "TABLETOLERANCE",
    "type": "Symbol",
    "default": "<default>",
    "required": true,
    "unit": "NoUnit",
    "desc": "Define the upper and lower limits of pressure and temperature allowed in the simulation. OFF: The limits will be the ones specified in the fluid tables (recommended). ON: This option should only be used when old PVT files with too narrow pressure/temperature ranges cannot be reproduced and improved."
   },
   {
    "name": "TBOILING",
    "type": "RealList",
    "default": "1.0",
    "required": false,
    "unit": "s",
    "desc": "Time constant for mass transfer from liquid phase to gas phase due to boiling for components in COMPONENT. (Non-equilibrium delay constant). Only for STEAMWATER-HC."
   },
   {
    "name": "TBOILING",
    "type": "RealList",
    "default": "1.0",
    "required": false,
    "unit": "s",
    "desc": "Time constant for mass transfer from liquid phase to gas phase due to boiling for components in COMPONENT. (Non-equilibrium delay constant). Only for STEAMWATER-HC."
   },
   {
    "name": "TC",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "C",
    "desc": "Critical temperature. Only for SINGLECOMPONENT=OTHER."
   },
   {
    "name": "TCONDENSATION",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "s",
    "desc": "Time constant for mass transfer from gas phase to liquid phase (Non-equilibrium delay constant). When COMPOSITIONAL=ON, the default value is no delay and each value must have a corresponding component in COMPONENT. When COMPOSITIONAL=STEAMWATER-HC, TCONDENSATION may be defined as a time series and t"
   },
   {
    "name": "TCONDENSATION",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "s",
    "desc": "Time constant for mass transfer from gas phase to liquid phase (Non-equilibrium delay constant). When COMPOSITIONAL=ON, the default value is no delay and each value must have a corresponding component in COMPONENT. When COMPOSITIONAL=STEAMWATER-HC, TCONDENSATION may be defined as a time series and t"
   },
   {
    "name": "TEMPERATURE",
    "type": "Symbol",
    "default": "WALL",
    "required": true,
    "unit": "NoUnit",
    "desc": "Specify the desired temperature calculation option. OFF: No temperature calculation, initial values are used. ADIABATIC: No energy exchange with the walls. Adiabatic flow is assumed. UGIVEN: Total heat transfer coefficient for the pipe-wall is given. No wall temperatures are calculated. WALL: Heat t"
   },
   {
    "name": "TIME",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "s",
    "desc": "Time series for the SETPOINT key."
   },
   {
    "name": "TIME",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "s",
    "desc": "Time series for the SETPOINT key."
   },
   {
    "name": "TIME",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "s",
    "desc": "Time series for the SETPOINT key."
   },
   {
    "name": "TIME",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "s",
    "desc": "Time series for the SETPOINT key."
   },
   {
    "name": "TIME",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "s",
    "desc": "Time series for the SETPOINT key."
   },
   {
    "name": "TIME",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "s",
    "desc": "Time series for the SETPOINT key."
   },
   {
    "name": "TIME",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "s",
    "desc": "Time series for the SETPOINT key."
   },
   {
    "name": "TITLE",
    "type": "String",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Case title."
   },
   {
    "name": "TOLRESFLOW",
    "type": "Real",
    "default": "0.5",
    "required": false,
    "unit": "NoUnit",
    "desc": "Tolerance (in bara) to use in the computation of flow sensitivities. Minimum value allowed=0.001, maximum=1."
   },
   {
    "name": "TRACERFEED",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Tracer label that the tracer type variables are plotted for."
   },
   {
    "name": "TRACERTRACKING",
    "type": "Symbol",
    "default": "OFF",
    "required": true,
    "unit": "NoUnit",
    "desc": "Switch for using tracertracking"
   },
   {
    "name": "TVAPORIZATION",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "s",
    "desc": "Time constant for mass transfer from liquid phase to gas phase (Non-equilibrium delay constant). When COMPOSITIONAL=ON, the default value is no delay and each value must have a corresponding component in COMPONENT. When COMPOSITIONAL=STEAMWATER-HC TVAPORIZATION may be defined as a time series and th"
   },
   {
    "name": "TYPE",
    "type": "Symbol",
    "default": "VERTICALPOINTS",
    "required": true,
    "unit": "NoUnit",
    "desc": "Type of ambient data input. If TYPE = VERTICALPOINTS, ambient heat transfer coefficient, ambient temperature, radiation and emissivity will be linearly interpolated in the vertical axis between AMBIENTDATA definitions. For TYPE = SIMPLEBURIED, only a single AMBIENTDATA can be defined but different a"
   },
   {
    "name": "TYPE",
    "type": "Symbol",
    "default": "VERTICALPOINTS",
    "required": true,
    "unit": "NoUnit",
    "desc": "Type of ambient data input. If TYPE = VERTICALPOINTS, ambient heat transfer coefficient, ambient temperature, radiation and emissivity will be linearly interpolated in the vertical axis between AMBIENTDATA definitions. For TYPE = SIMPLEBURIED, only a single AMBIENTDATA can be defined but different a"
   },
   {
    "name": "UBCOEFF1",
    "type": "Real",
    "default": "1.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Tuning coefficient 1 in Taylor bubble velocity calculation (with and without SLUGTRACKING)."
   },
   {
    "name": "UBCOEFF2",
    "type": "Real",
    "default": "1.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Tuning coefficient 2 in Taylor bubble velocity calculation (with and without SLUGTRACKING)."
   },
   {
    "name": "UDFEEDFILE",
    "type": "String",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Name of User Defined (UD) feed file (used by the Plug-in module). Note that only one file can be specified. The file can contain several feeds."
   },
   {
    "name": "UDPLUGIN",
    "type": "Symbol",
    "default": "OFF",
    "required": true,
    "unit": "NoUnit",
    "desc": "Set to ON to use User Defined phases and a plugin dll"
   },
   {
    "name": "UDPVTFILE",
    "type": "StringList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Name of User Defined (UD) property file (used by the Plug-in module)"
   },
   {
    "name": "UDVARIABLES",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "NoUnit",
    "desc": "List of user-defined variables to be plotted. Write ALL to plot all variables defined in the PlugIn dll."
   },
   {
    "name": "VARIABLE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "ValueUnitPair",
    "desc": "List of variables to be printed. Units may be specified."
   },
   {
    "name": "VARIABLE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "ValueUnitPair",
    "desc": "List of variables to be printed. Units may be specified."
   },
   {
    "name": "VARIABLE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "ValueUnitPair",
    "desc": "List of variables to be printed. Units may be specified."
   },
   {
    "name": "VARIABLE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "ValueUnitPair",
    "desc": "List of variables to be printed. Units may be specified."
   },
   {
    "name": "VARIABLE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "ValueUnitPair",
    "desc": "List of variables to be printed. Units may be specified."
   },
   {
    "name": "VELFRONT",
    "type": "Symbol",
    "default": "OFF",
    "required": true,
    "unit": "NoUnit",
    "desc": "Time-step control based on propagation of velocity change in section from one time step to the next."
   },
   {
    "name": "VELFRONTFACTOR",
    "type": "Real",
    "default": "0.05",
    "required": false,
    "unit": "NoUnit",
    "desc": "Tuning factor for propagation of velocity change time-step criterion."
   },
   {
    "name": "VELOCITY",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "m/s",
    "desc": "Speed of ambient fluid. If HOUTEROPTION is AIR, default is 4 m/s. If HOUTEROPTION is WATER, default is 1 m/s. Input can either be a single value (constant along bundle length), two values (length-interpolated) or given explicitly for each section."
   },
   {
    "name": "VELOCITYDIFFERENCE",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "m/s",
    "desc": "Define the velocity difference between the oil and water phases."
   },
   {
    "name": "VELOCITYFACTOR",
    "type": "Real",
    "default": "0.05",
    "required": false,
    "unit": "NoUnit",
    "desc": "Tuning factor for velocity change time-step criterion."
   },
   {
    "name": "VISCMOD",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Viscosity tuning factors corresponding to given WATERCUT values. Used if DISPERSIONVISC=OFF."
   },
   {
    "name": "VISCPRESS",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "Pa",
    "desc": "The pressure at which the viscosity is measured."
   },
   {
    "name": "VISCREL",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Relative viscosity for a given dispersed phase volume fraction (PHIREL). Used if DISPMODEL=EXPERIMENT."
   },
   {
    "name": "VISCTEMP",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "C",
    "desc": "The temperature at which the viscosity is measured."
   },
   {
    "name": "VISX",
    "type": "Real",
    "default": "1.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Viscosity tuning factor. Only for SINGLECOMPONENT=OTHER."
   },
   {
    "name": "VKH",
    "type": "Symbol",
    "default": "ON",
    "required": true,
    "unit": "NoUnit",
    "desc": "Use Viscous Kelvin-Helmoltz to compute flow regime transition (ON)"
   },
   {
    "name": "VOIDINSLUG",
    "type": "Real",
    "default": "1.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Tuning coefficient for void in horizontal slug (with and without SLUGTRACKING)."
   },
   {
    "name": "VOIDINVERTSLUG",
    "type": "Real",
    "default": "1.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Tuning coefficient for void in vertical slug (with and without SLUGTRACKING)."
   },
   {
    "name": "VOLX",
    "type": "RealList",
    "default": "0.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Volume tuning factor. Only for SINGLECOMPONENT=OTHER."
   },
   {
    "name": "VPCFILE",
    "type": "String",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Name of VPC (Valve Performance Clearinghouse) database file"
   },
   {
    "name": "WATERCOMPONENT",
    "type": "Symbol",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Ref. to blackoil component label of type water."
   },
   {
    "name": "WATERCUT",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "-",
    "desc": "Watercut values corresponding to a given viscosity tuning factor (VISCMOD). Used if DISPERSIONVISC=OFF."
   },
   {
    "name": "WATERCUT",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "-",
    "desc": "Watercut values corresponding to a given viscosity tuning factor (VISCMOD). Used if DISPERSIONVISC=OFF."
   },
   {
    "name": "WATERDIFFUSIVITY",
    "type": "Real",
    "default": "1",
    "required": false,
    "unit": "NoUnit",
    "desc": "Water diffusivity tuning coefficient."
   },
   {
    "name": "WATERSLIP",
    "type": "Symbol",
    "default": "ON",
    "required": true,
    "unit": "NoUnit",
    "desc": "ON: Oil/water slip velocity is calculated within the flow model. OFF: No velocity difference. CONSTANT: A constant velocity difference between oil and water is specified. Should be used with great care."
   },
   {
    "name": "WATERSPECIFICGRAVITY",
    "type": "Real",
    "default": "1.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Water specific gravity (water density/fresh water density). Used in order to include density effect on water due to components other than salt, e.g. MEG."
   },
   {
    "name": "WAXDEPOSITION",
    "type": "Symbol",
    "default": "OFF",
    "required": true,
    "unit": "NoUnit",
    "desc": "Switch wax deposition model on or off."
   },
   {
    "name": "WAXFILE",
    "type": "String",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Name of the file containing the WAX table. Note that only one wax table can be specified."
   },
   {
    "name": "WRITE",
    "type": "Symbol",
    "default": "OVERWRITE",
    "required": true,
    "unit": "NoUnit",
    "desc": "OVERWRITE: Replace any existing restart file with the current data. APPEND: Add data to an existing restart file. OFF: No restart data is written to file."
   },
   {
    "name": "WRITE",
    "type": "Symbol",
    "default": "OVERWRITE",
    "required": true,
    "unit": "NoUnit",
    "desc": "OVERWRITE: Replace any existing restart file with the current data. APPEND: Add data to an existing restart file. OFF: No restart data is written to file."
   },
   {
    "name": "WRITEFILE",
    "type": "Symbol",
    "default": "ON",
    "required": true,
    "unit": "NoUnit",
    "desc": "Enable plotting to file"
   },
   {
    "name": "WRITEFILE",
    "type": "Symbol",
    "default": "ON",
    "required": true,
    "unit": "NoUnit",
    "desc": "Enable plotting to file"
   },
   {
    "name": "WRITEFILE",
    "type": "Symbol",
    "default": "ON",
    "required": true,
    "unit": "NoUnit",
    "desc": "Enable plotting to file"
   },
   {
    "name": "WRITEFILE",
    "type": "Symbol",
    "default": "ON",
    "required": true,
    "unit": "NoUnit",
    "desc": "Enable plotting to file"
   },
   {
    "name": "WRITEFORMAT",
    "type": "Symbol",
    "default": "BINARY",
    "required": true,
    "unit": "NoUnit",
    "desc": "Restart file format. BINARY: faster file handling but the files will be platform dependent. ASCII: slower file handling but files will be portable."
   },
   {
    "name": "WRITEPVTFILES",
    "type": "Symbol",
    "default": "NO",
    "required": true,
    "unit": "NoUnit",
    "desc": "For STEAMWATER-HC and SINGLE only. YES: PVT table file(s) and saturation line file are written for steam and single component properties."
   },
   {
    "name": "WRITERHEOLOGYFILES",
    "type": "Symbol",
    "default": "NO",
    "required": true,
    "unit": "NoUnit",
    "desc": "YES:  A rheology file is stored for each FANNFILE given on the FILES keyword. NO: A rheology file is created and used but not stored. If YES, a file with  extension \".genrheofit\"  is also created where the fitted parameters and the calculated shear stresses are stored"
   },
   {
    "name": "WRITETIME",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "s",
    "desc": "A specific time or time series when restart data is written to the restart file."
   },
   {
    "name": "WRITETIME",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "s",
    "desc": "A specific time or time series when restart data is written to the restart file."
   },
   {
    "name": "XMAX",
    "type": "Real",
    "default": "0.01",
    "required": false,
    "unit": "m",
    "desc": "Maximum value plotted on the abscissa (x-coordinate)"
   },
   {
    "name": "YIELDSTRL",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "Pa",
    "desc": "Yield stress for hydrocarbon liquid phase in the complex viscosity and complex fluid models."
   },
   {
    "name": "YIELDSTRW",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "Pa",
    "desc": "Yield stress for water phase in the complex viscosity and complex fluid models."
   }
  ]
 },
 "ESDController": {
  "olgaBlock": "ESDController",
  "cfBlock": null,
  "count": 21,
  "keywords": [
   {
    "name": "CLOSINGTIME",
    "type": "Real",
    "default": "10.0",
    "required": false,
    "unit": "s",
    "desc": "Time required to change valve settings or compressor speed from maximum to minimum value."
   },
   {
    "name": "DELAY",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "s",
    "desc": "Time from when the measured value is read to when it is used by the controller."
   },
   {
    "name": "DTPLOT",
    "type": "Real",
    "default": "0",
    "required": false,
    "unit": "s",
    "desc": "Interval for update of server data."
   },
   {
    "name": "EXPOSE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "NoUnit",
    "desc": "States which keys should be made available as input variables on the OPC server."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "MANUALOUTPUT",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Manual output."
   },
   {
    "name": "MAXCHANGE",
    "type": "Real",
    "default": "0.2",
    "required": false,
    "unit": "NoUnit",
    "desc": "Analog controller: Maximum allowed change in controller output signal from one time-step to the next. This restriction is used by the time-step control. If the change in output exceeds this value, OLGA will go back to the previous point in time and integrate with a shorter time-step. Digital control"
   },
   {
    "name": "MAXSIGNAL",
    "type": "Real",
    "default": "1.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Maximum output signal."
   },
   {
    "name": "MINSIGNAL",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Minimum output signal."
   },
   {
    "name": "MODE",
    "type": "SymbolList",
    "default": "EXTERNALSETPOINT",
    "required": true,
    "unit": "NoUnit",
    "desc": "AUTOMATIC: The setpoint is defined on the controller. MANUAL: The controller output is given by key MANUALOUTPUT. EXTERNALSIGNAL: The controller output is given by the controller connected to the SIGNAL terminal. EXTERNALSETPOINT the setpoint is given by the controller connected to the SETPOINT term"
   },
   {
    "name": "OPENINGTIME",
    "type": "Real",
    "default": "10.0",
    "required": false,
    "unit": "s",
    "desc": "Time required to change valve settings or compressor speed from minimum to maximum value."
   },
   {
    "name": "OPENMODE",
    "type": "Symbol",
    "default": "ABOVE",
    "required": true,
    "unit": "NoUnit",
    "desc": "Either ABOVE or BELOW depending on whether the valve is to close when the signal goes above or below the setpoint."
   },
   {
    "name": "RESET",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "The valve closes if the input variable gets below or exceeds the reset value depending on OPENMODE. The list refers to the list of measured signals."
   },
   {
    "name": "SAMPLETIME",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "s",
    "desc": "Time interval between each sampling of input. Activates digital controller option."
   },
   {
    "name": "SETPOINT",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Setpoint values."
   },
   {
    "name": "STROKETIME",
    "type": "Real",
    "default": "10.0",
    "required": false,
    "unit": "s",
    "desc": "Stroke or actuator time. Time required to change valve settings or compressor speed from minimum to maximum value and vice versa."
   },
   {
    "name": "TIME",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "s",
    "desc": "Time series for the SETPOINT key."
   },
   {
    "name": "TIMESTEPCONTROL",
    "type": "Symbol",
    "default": "ON",
    "required": true,
    "unit": "NoUnit",
    "desc": "If TIMESTEPCONTROL=OFF the time step control is bypassed. If STROKETIME is less than DTMIN the time step control is also bypassed."
   },
   {
    "name": "VARIABLE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "ValueUnitPair",
    "desc": "List of variables to be printed. Units may be specified."
   },
   {
    "name": "VARIABLE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "ValueUnitPair",
    "desc": "List of variables to be printed. Units may be specified."
   },
   {
    "name": "VARIABLE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "ValueUnitPair",
    "desc": "List of variables to be printed. Units may be specified."
   }
  ]
 },
 "FlowPath": {
  "olgaBlock": "FlowPath",
  "cfBlock": "pipes",
  "count": 890,
  "keywords": [
   {
    "name": "-",
    "type": "",
    "default": "FromTo",
    "required": false,
    "unit": "R",
    "desc": "RWCAD"
   },
   {
    "name": "ABSPOSITION",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Position where the variable will be plotted. Absolute position. Distance from bundle start position"
   },
   {
    "name": "ABSPOSITION",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Position where the variable will be plotted. Absolute position. Distance from bundle start position"
   },
   {
    "name": "ABSPOSITION",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Position where the variable will be plotted. Absolute position. Distance from bundle start position"
   },
   {
    "name": "ABSPOSITION",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Position where the variable will be plotted. Absolute position. Distance from bundle start position"
   },
   {
    "name": "ABSPOSITION",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Position where the variable will be plotted. Absolute position. Distance from bundle start position"
   },
   {
    "name": "ABSPOSITION",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Position where the variable will be plotted. Absolute position. Distance from bundle start position"
   },
   {
    "name": "ABSPOSITION",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Position where the variable will be plotted. Absolute position. Distance from bundle start position"
   },
   {
    "name": "ABSPOSITION",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Position where the variable will be plotted. Absolute position. Distance from bundle start position"
   },
   {
    "name": "ABSPOSITION",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Position where the variable will be plotted. Absolute position. Distance from bundle start position"
   },
   {
    "name": "ABSPOSITION",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Position where the variable will be plotted. Absolute position. Distance from bundle start position"
   },
   {
    "name": "ABSPOSITION",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Position where the variable will be plotted. Absolute position. Distance from bundle start position"
   },
   {
    "name": "ABSPOSITION",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Position where the variable will be plotted. Absolute position. Distance from bundle start position"
   },
   {
    "name": "ABSPOSITION",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Position where the variable will be plotted. Absolute position. Distance from bundle start position"
   },
   {
    "name": "ABSPOSITION",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Position where the variable will be plotted. Absolute position. Distance from bundle start position"
   },
   {
    "name": "ABSPOSITION",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Position where the variable will be plotted. Absolute position. Distance from bundle start position"
   },
   {
    "name": "ABSPOSITION",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Position where the variable will be plotted. Absolute position. Distance from bundle start position"
   },
   {
    "name": "ABSPOSITION",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Position where the variable will be plotted. Absolute position. Distance from bundle start position"
   },
   {
    "name": "ABSPOSITION",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Position where the variable will be plotted. Absolute position. Distance from bundle start position"
   },
   {
    "name": "ABSPOSITION",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Position where the variable will be plotted. Absolute position. Distance from bundle start position"
   },
   {
    "name": "ABSPOSITION",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Position where the variable will be plotted. Absolute position. Distance from bundle start position"
   },
   {
    "name": "ABSPOSITION",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Position where the variable will be plotted. Absolute position. Distance from bundle start position"
   },
   {
    "name": "ABSPOSITION",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Position where the variable will be plotted. Absolute position. Distance from bundle start position"
   },
   {
    "name": "ABSPOSITION",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Position where the variable will be plotted. Absolute position. Distance from bundle start position"
   },
   {
    "name": "ABSPOSITION",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Position where the variable will be plotted. Absolute position. Distance from bundle start position"
   },
   {
    "name": "ACCECOEFF",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "rad/s2",
    "desc": "Pump speed acceleration.  When recycle flow is over or below the limits, this value will be used to increase or decrease the pump speed."
   },
   {
    "name": "ACCECOEFF",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "rad/s2",
    "desc": "Pump speed acceleration.  When recycle flow is over or below the limits, this value will be used to increase or decrease the pump speed."
   },
   {
    "name": "ACOEFFICIENT",
    "type": "Real",
    "default": "1.6",
    "required": false,
    "unit": "NoUnit",
    "desc": "Experimentally determined exponent for calculating the mechanical friction loss."
   },
   {
    "name": "ACTIVATE",
    "type": "SymbolList",
    "default": "AUTOMATIC",
    "required": false,
    "unit": "NoUnit",
    "desc": "Activate (ON), deactivate (OFF),  or let OLGA determine where and when to activate (AUTOMATIC) SHUTIN."
   },
   {
    "name": "AGAS",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "coefficient A in Robertson-Stiff rheology model for gas phase"
   },
   {
    "name": "AGEGROUPID",
    "type": "IntegerList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Age group for plotting inhibitors variables with aging effect, e.g. Kinetic hydrate inhibitor (KHI)."
   },
   {
    "name": "AGEGROUPID",
    "type": "IntegerList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Age group for plotting inhibitors variables with aging effect, e.g. Kinetic hydrate inhibitor (KHI)."
   },
   {
    "name": "AGEGROUPID",
    "type": "IntegerList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Age group for plotting inhibitors variables with aging effect, e.g. Kinetic hydrate inhibitor (KHI)."
   },
   {
    "name": "AGEGROUPID",
    "type": "IntegerList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Age group for plotting inhibitors variables with aging effect, e.g. Kinetic hydrate inhibitor (KHI)."
   },
   {
    "name": "AGEGROUPID",
    "type": "IntegerList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Age group for plotting inhibitors variables with aging effect, e.g. Kinetic hydrate inhibitor (KHI)."
   },
   {
    "name": "AGEINGOPT",
    "type": "Symbol",
    "default": "CONSTANT",
    "required": true,
    "unit": "NoUnit",
    "desc": "Options for treatment of porosity of deposited wax as function of time. If CONSTANT, no aging mechanism is activated. The porosity will either be directly given by WAXPOROSITY or an average value calculated by OLGA . If AGEING, INITPOROSITY, HARDPOROSITY and AGEINGTIME will be used to find change in"
   },
   {
    "name": "AGEINGTIME",
    "type": "Real",
    "default": "7",
    "required": false,
    "unit": "d",
    "desc": "Time for reduction of porosity from INITPOROSITY to HARDPOROSITY. Used to describe change in porosity with time due to aging."
   },
   {
    "name": "ALFA",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "For TEMPDEPENDENCY=ON. Constant used for a temperature dependent GLV. 0 means that the bellows temperature equals the injection temperature, 1 means the production temperature, and interpolation for <0,1>."
   },
   {
    "name": "ANGLEDIAMPOWER",
    "type": "RealList",
    "default": "1.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Power of diameter scaling in inclination sensitive part of droplet entrainment function"
   },
   {
    "name": "ANGLESCALE",
    "type": "RealList",
    "default": "1.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Scaling of inclination sensitive part in droplet entrainment function"
   },
   {
    "name": "AOIL",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "coefficient A in Robertson-Stiff rheology model for oil phase"
   },
   {
    "name": "AREA",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "m2",
    "desc": "Total cross-sectional flow area in case of equivalent pipes. Equivalent pipe means one single pipe representing a number of equal parallel pipes with a correct total flow area."
   },
   {
    "name": "AREA",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "m2",
    "desc": "Total cross-sectional flow area in case of equivalent pipes. Equivalent pipe means one single pipe representing a number of equal parallel pipes with a correct total flow area."
   },
   {
    "name": "AUTOONSET",
    "type": "Real",
    "default": "1",
    "required": false,
    "unit": "NoUnit",
    "desc": "Controls the activation of the shutin-model when ACTIVATE=AUTOMATIC (not relevant otherwise). Valid input ranges from 0 to 2, the first corresponding to ACTIVATE=OFF and the latter to ACTIVATE=ON. The default value is 1.0."
   },
   {
    "name": "AWATER",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "coefficient A in Robertson-Stiff rheology model for water phase"
   },
   {
    "name": "BACKPRESSURE",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "Pa",
    "desc": "Leak back pressure."
   },
   {
    "name": "BACKPRESSUREVALVE",
    "type": "Symbol",
    "default": "NO",
    "required": true,
    "unit": "NoUnit",
    "desc": "Select Yes/No to include/exclude the backpressure valve."
   },
   {
    "name": "BCOEFFICIENT",
    "type": "Real",
    "default": "1.6",
    "required": false,
    "unit": "NoUnit",
    "desc": "Experimentally determined exponent for calculating the viscous friction loss."
   },
   {
    "name": "BEDFORMATION",
    "type": "RealList",
    "default": "0.0",
    "required": false,
    "unit": "kg/m",
    "desc": "The amount of bed initially deposited in each section"
   },
   {
    "name": "BELLOWSPRESSURE",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "Pa",
    "desc": "For TEMPDEPENDENCY=ON. Pressure in GLV bellows (dome) at REFTEMPERATURE, used for a temperature dependent GLV."
   },
   {
    "name": "BENDCORRECTION",
    "type": "Integer",
    "default": "1",
    "required": false,
    "unit": "NoUnit",
    "desc": "Correction of gravity terms in bends. 0: No correction. 1: Correction turned on."
   },
   {
    "name": "BGAS",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "coefficient B in Robertson-Stiff rheology model for gas phase"
   },
   {
    "name": "BICARBONATE",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Total alkalinity of the aqueous bulk phase in Molar (M=mol/l)."
   },
   {
    "name": "BLOCKINDEX_I",
    "type": "Integer",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "ECLIPSE block index of the x-axis, defining the position of this connection. If local grid refinement is used in ECLIPSE, the index refers to the local grid."
   },
   {
    "name": "BLOCKINDEX_J",
    "type": "Integer",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "ECLIPSE block index of the y-axis, defining the position of this connection. If local grid refinement is used in ECLIPSE, the index refers to the local grid."
   },
   {
    "name": "BLOCKINDEX_K",
    "type": "Integer",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "ECLIPSE block index of the z-axis, defining the position of this connection. If local grid refinement is used in ECLIPSE, the index refers to the local grid."
   },
   {
    "name": "BOIL",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "coefficient B in Robertson-Stiff rheology model for oil phase"
   },
   {
    "name": "BORNEMANNPUMP",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Bornemann pump for which the variable is to be plotted."
   },
   {
    "name": "BORNEMANNPUMP",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Bornemann pump for which the variable is to be plotted."
   },
   {
    "name": "BORNEMANNPUMP",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Bornemann pump for which the variable is to be plotted."
   },
   {
    "name": "BOTTOMPOSITION",
    "type": "Symbol",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Position of the bottom of the reservoir contact."
   },
   {
    "name": "BOTTOMPRESSURE",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "Pa",
    "desc": "Pressure at the bottom of the reservoir contact, may vary with TIME."
   },
   {
    "name": "BOTTOMTEMPERATURE",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "C",
    "desc": "Temperature at the bottom of the reservoir contact, may vary with TIME."
   },
   {
    "name": "BPVCD",
    "type": "Real",
    "default": "0.84",
    "required": false,
    "unit": "-",
    "desc": "Discharge coefficient of the backpressure valve."
   },
   {
    "name": "BPVDELTAP",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "Pa",
    "desc": "Back pressure valve differential pressure threshold value. The back pressure valve opens when the pressure upstream of the back pressure valve exceeds the pressure downstream by this value. Note upstream and downstream is relative to the direction of the back pressure valve and the direction of the "
   },
   {
    "name": "BPVDIAMETER",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Backpressure valve port size."
   },
   {
    "name": "BUBBLEVOID",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "-",
    "desc": "Minimum void required behind a level tail and ahead of a level front at initiation time"
   },
   {
    "name": "BWATER",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "coefficient B in Robertson-Stiff rheology model for water phase"
   },
   {
    "name": "BYCD",
    "type": "Real",
    "default": "0.84",
    "required": false,
    "unit": "NoUnit",
    "desc": "Bypass valve discharge coefficient."
   },
   {
    "name": "BYCHECK",
    "type": "Symbol",
    "default": "NO",
    "required": false,
    "unit": "NoUnit",
    "desc": "Set to YES if the bypass line has a check valve."
   },
   {
    "name": "BYCVTABLE",
    "type": "Symbol",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Label of table for bypass valve characteristics."
   },
   {
    "name": "BYDIAMETER",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "m",
    "desc": "Diameter of the valve in the bypass flow line."
   },
   {
    "name": "BYDIAMETER",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "m",
    "desc": "Diameter of the valve in the bypass flow line."
   },
   {
    "name": "BYDIAMETER",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "m",
    "desc": "Diameter of the valve in the bypass flow line."
   },
   {
    "name": "BYSTROKETIME",
    "type": "Real",
    "default": "10.0",
    "required": false,
    "unit": "s",
    "desc": "Stroke time of bypass valve."
   },
   {
    "name": "CAPACITY",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "J/kg-C",
    "desc": "Heat capacity of ambient fluid. If HOUTEROPTION is AIR, 1005 J/KG-K is used. If HOUTEROPTION is WATER, 3978 J/KG-K is used. Input can either be a single value (constant along bundle length), two values (length-interpolated) or given explicitly for each section."
   },
   {
    "name": "CAPACITY",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "J/kg-C",
    "desc": "Heat capacity of ambient fluid. If HOUTEROPTION is AIR, 1005 J/KG-K is used. If HOUTEROPTION is WATER, 3978 J/KG-K is used. Input can either be a single value (constant along bundle length), two values (length-interpolated) or given explicitly for each section."
   },
   {
    "name": "CD",
    "type": "Real",
    "default": "0.84",
    "required": false,
    "unit": "NoUnit",
    "desc": "Discharge coefficient. Used for pressure driven source."
   },
   {
    "name": "CD",
    "type": "Real",
    "default": "0.84",
    "required": false,
    "unit": "NoUnit",
    "desc": "Discharge coefficient. Used for pressure driven source."
   },
   {
    "name": "CD",
    "type": "Real",
    "default": "0.84",
    "required": false,
    "unit": "NoUnit",
    "desc": "Discharge coefficient. Used for pressure driven source."
   },
   {
    "name": "CD",
    "type": "Real",
    "default": "0.84",
    "required": false,
    "unit": "NoUnit",
    "desc": "Discharge coefficient. Used for pressure driven source."
   },
   {
    "name": "CD",
    "type": "Real",
    "default": "0.84",
    "required": false,
    "unit": "NoUnit",
    "desc": "Discharge coefficient. Used for pressure driven source."
   },
   {
    "name": "CENTRIFUGALPUMP",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Centrifugal pump for which the variable is to be plotted."
   },
   {
    "name": "CENTRIFUGALPUMP",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Centrifugal pump for which the variable is to be plotted."
   },
   {
    "name": "CENTRIFUGALPUMP",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Centrifugal pump for which the variable is to be plotted."
   },
   {
    "name": "CF",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "-",
    "desc": "Ratio between gas and liquid sizing coefficient."
   },
   {
    "name": "CF",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "-",
    "desc": "Ratio between gas and liquid sizing coefficient."
   },
   {
    "name": "CF",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "-",
    "desc": "Ratio between gas and liquid sizing coefficient."
   },
   {
    "name": "CFL",
    "type": "Symbol",
    "default": "ON",
    "required": true,
    "unit": "NoUnit",
    "desc": "The Courant-Friedrichs-Lewy (CFL) criterion based on the mass flow velocities and interfacial wave speeds."
   },
   {
    "name": "CFLFACTOR",
    "type": "Real",
    "default": "0.8",
    "required": false,
    "unit": "NoUnit",
    "desc": "Tuning factor for the CFL time-step criterion."
   },
   {
    "name": "CGAS",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "coefficient C in Robertson-Stiff rheology model for gas phase"
   },
   {
    "name": "CGR",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "Sm3/Sm3",
    "desc": "Condensate-gas ratio. By default, CGR from the PVT table is used."
   },
   {
    "name": "CGR",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "Sm3/Sm3",
    "desc": "Condensate-gas ratio. By default, CGR from the PVT table is used."
   },
   {
    "name": "CHECKVALVE",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Checkvalve for which the variable is to be plotted."
   },
   {
    "name": "CHECKVALVE",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Checkvalve for which the variable is to be plotted."
   },
   {
    "name": "CHECKVALVE",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Checkvalve for which the variable is to be plotted."
   },
   {
    "name": "CHECKVALVE",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Checkvalve for which the variable is to be plotted."
   },
   {
    "name": "CHOKECV",
    "type": "Real",
    "default": "70",
    "required": false,
    "unit": "NoUnit",
    "desc": "Recirculation choke sizing coefficient. Maximum CV value specified is used to scale a standard CV characteristic curve."
   },
   {
    "name": "CHOKECVTABLE",
    "type": "Symbol",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Label of table for recirculation choke characteristics."
   },
   {
    "name": "CHOKEDEADBAND",
    "type": "Real",
    "default": "1",
    "required": false,
    "unit": "s",
    "desc": "Choke dead band time before opening/closing of the recirculation choke for minimum flow controller."
   },
   {
    "name": "CHOKEMINOPENING",
    "type": "RealList",
    "default": "0.0",
    "required": false,
    "unit": "-",
    "desc": "Minimum recirculation choke opening. The recirculation choke will not be allowed to close more than this value."
   },
   {
    "name": "CHOKERATE",
    "type": "Real",
    "default": "0.0033333333",
    "required": false,
    "unit": "1/s",
    "desc": "Change rate of recirculation choke opening/closing control. Used for minimum flow controller and CHOKEPOSSET."
   },
   {
    "name": "CHOKERATESLOW",
    "type": "Real",
    "default": "0.00033333333",
    "required": false,
    "unit": "1/s",
    "desc": "Change rate of recirculation choke opening/closing control for RELFLOWCONTR. Normally slower control than CHOKERATE."
   },
   {
    "name": "CHOKESIZE",
    "type": "Symbol",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Size of choke in units of 1/64 inches, required dependent on valve name, correlation used, and portsize. Use -1 if no choke is present."
   },
   {
    "name": "CHOKETIME",
    "type": "RealList",
    "default": "0.0",
    "required": false,
    "unit": "s",
    "desc": "Time series for CHOKEPOSSET, RELFLOWCONTR and CHOKEMINOPEN. Note that there is a stepwise change in values for the time points."
   },
   {
    "name": "CLEARANCERATIO",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "-",
    "desc": "Ratio between clearance volume and swept volume, used in volume efficiency calculation."
   },
   {
    "name": "CO2FRACTION",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Mole percentage of CO2 in gas phase."
   },
   {
    "name": "COEFSHEAR",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "kg/m2",
    "desc": "Shear deposition rate constant for deposition of precipitated wax."
   },
   {
    "name": "COEFTYPE",
    "type": "Symbol",
    "default": "TOTAL",
    "required": true,
    "unit": "NoUnit",
    "desc": "TOTAL: Production and injection coefficents are given for the entire reservoir contact zone.  PERMETER: Production and injection parameters are given per meter."
   },
   {
    "name": "COIL",
    "type": "Real",
    "default": "1.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Weighting factor for hydrate velocity related to oil velocity"
   },
   {
    "name": "COIL",
    "type": "Real",
    "default": "1.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Weighting factor for hydrate velocity related to oil velocity"
   },
   {
    "name": "COMPONENT",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Components to specify delay constants for (defined in feed file)."
   },
   {
    "name": "COMPONENT",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Components to specify delay constants for (defined in feed file)."
   },
   {
    "name": "COMPONENT",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Components to specify delay constants for (defined in feed file)."
   },
   {
    "name": "COMPONENT",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Components to specify delay constants for (defined in feed file)."
   },
   {
    "name": "COMPONENT",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Components to specify delay constants for (defined in feed file)."
   },
   {
    "name": "COMPONENT",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Components to specify delay constants for (defined in feed file)."
   },
   {
    "name": "COMPRDATA",
    "type": "Symbol",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Name of compressor data. This refers to a label in the compressor characteristics file."
   },
   {
    "name": "COMPRESSOR",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Compressor for which the variable is to be plotted."
   },
   {
    "name": "COMPRESSOR",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Compressor for which the variable is to be plotted."
   },
   {
    "name": "COMPRESSOR",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Compressor for which the variable is to be plotted."
   },
   {
    "name": "CONDUCTIVITY",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "W/m-C",
    "desc": "Thermal conductivity of ambient fluid. If HOUTEROPTION is AIR, 0.0251 W/mK is used. If HOUTEROPTION is WATER, 0.587 W/mK is used. Input can either be a single value (constant along bundle length), two values (length-interpolated) or given explicitly for each section."
   },
   {
    "name": "CONDUCTIVITY",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "W/m-C",
    "desc": "Thermal conductivity of ambient fluid. If HOUTEROPTION is AIR, 0.0251 W/mK is used. If HOUTEROPTION is WATER, 0.587 W/mK is used. Input can either be a single value (constant along bundle length), two values (length-interpolated) or given explicitly for each section."
   },
   {
    "name": "CONDUCTOPT",
    "type": "Symbol",
    "default": "MANUAL",
    "required": true,
    "unit": "NoUnit",
    "desc": "Options for pure wax thermal conductivity. TABLE: The wax conductivity is taken from the wax tables. MANUAL: The conductivity is given through the key CONDUCTIVITY.  Currently not available."
   },
   {
    "name": "CONTROLMODE",
    "type": "SymbolList",
    "default": "DEFAULT",
    "required": false,
    "unit": "NoUnit",
    "desc": "Determines whether to use PRESSURESETPOINT or SPEEDSETPOINT when both are given. DEFAULT lets the PRESSURESETPOINT and SPEEDSETPOINT input values select the controller. PRESSURESETPOINT will then have priority if both are specified."
   },
   {
    "name": "CONVTERMS",
    "type": "Symbol",
    "default": "TRUE",
    "required": false,
    "unit": "NoUnit",
    "desc": "Deactivate convective terms in momentum eq."
   },
   {
    "name": "COOLCAPACITY",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "W",
    "desc": "Maximum heat transfer rate from fluid flowing through the heat exchanger in the recycle loop."
   },
   {
    "name": "COOLER",
    "type": "Symbol",
    "default": "OFF",
    "required": false,
    "unit": "NoUnit",
    "desc": "Switch for turning on or off heat exchanger in recycle loop."
   },
   {
    "name": "CORRELATION",
    "type": "Symbol",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Correlation used to calculate the gas injection rate."
   },
   {
    "name": "CR",
    "type": "Real",
    "default": "1.0",
    "required": false,
    "unit": "-",
    "desc": "Recovery tuning. 1 gives maximum recovery and 0 gives zero recovery."
   },
   {
    "name": "CSMFATTRACTION",
    "type": "Symbol",
    "default": "NO",
    "required": false,
    "unit": "NoUnit",
    "desc": "[NO] Constant adhesion force between hydrate particles, FATTRACTION. [YES] Adhesion force between hydrate particles is calculated as a function of temperature."
   },
   {
    "name": "CSMPARTICLEDIAMETER",
    "type": "Symbol",
    "default": "NO",
    "required": false,
    "unit": "NoUnit",
    "desc": "NO: Use MEANDIAMETER. YES: Use diameter calculated by CSM."
   },
   {
    "name": "CSMSURFAREA",
    "type": "Symbol",
    "default": "NO",
    "required": false,
    "unit": "NoUnit",
    "desc": "NO: Surface area for hydrate formation is calculated by OLGA. (Recommended for Kinetic model) YES: Surface area for hydrate formation is calculated internally in CSM code based on the particle diameter. (Recommended for Transport model)"
   },
   {
    "name": "CURVEMODE",
    "type": "Symbol",
    "default": "TWOPHASE",
    "required": true,
    "unit": "NoUnit",
    "desc": "Curve input mode for centrifugal pump."
   },
   {
    "name": "CURVES",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "List of CENTPUMPCURVEs."
   },
   {
    "name": "CVTABLE",
    "type": "Symbol",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Label of table for inlet valve characteristics."
   },
   {
    "name": "CWATER",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Weighting factor for hydrate velocity related to water velocity"
   },
   {
    "name": "CWATER",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Weighting factor for hydrate velocity related to water velocity"
   },
   {
    "name": "DCOEFF1",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "1/rpm",
    "desc": "Relative change in pump pressure increase with pump speed."
   },
   {
    "name": "DCOEFF2",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "1/m3/s",
    "desc": "Relative change in pump pressure increase with flow rate."
   },
   {
    "name": "DCOEFF3",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Relative reduction in pump pressure increase with gas volume fraction."
   },
   {
    "name": "DELAYCONSTANT",
    "type": "Real",
    "default": "150",
    "required": false,
    "unit": "NoUnit",
    "desc": "Number of pipe diameters a slug needs to propagate before the next hydrodynamic slug is initiated."
   },
   {
    "name": "DELTAPRESSURE",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "Pa",
    "desc": "Pressure increase over pump."
   },
   {
    "name": "DENSITY",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "kg/m3",
    "desc": "Density of ambient fluid. If HOUTEROPTION is AIR, 1.217 kg/m3 is used. If HOUTEROPTION is WATER, 1028.4 kg/m3 is used. Input can either be a single value (constant along bundle length), two values (length-interpolated) or given explicitly for each section."
   },
   {
    "name": "DENSITY",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "kg/m3",
    "desc": "Density of ambient fluid. If HOUTEROPTION is AIR, 1.217 kg/m3 is used. If HOUTEROPTION is WATER, 1028.4 kg/m3 is used. Input can either be a single value (constant along bundle length), two values (length-interpolated) or given explicitly for each section."
   },
   {
    "name": "DENSITYR",
    "type": "Real",
    "default": "900",
    "required": false,
    "unit": "kg/m3",
    "desc": "Rated pump density."
   },
   {
    "name": "DENSITYR",
    "type": "Real",
    "default": "900",
    "required": false,
    "unit": "kg/m3",
    "desc": "Rated pump density."
   },
   {
    "name": "DGGDP",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "kg/s-Pa",
    "desc": "Gas mass flow - pressure differential"
   },
   {
    "name": "DGLTHLDP",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "kg/s-Pa",
    "desc": "Oil mass flow - pressure differential"
   },
   {
    "name": "DGLTWTDP",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "kg/s-Pa",
    "desc": "Water mass flow - pressure differential"
   },
   {
    "name": "DIAMETER",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Hydraulic diameter of the pipe. Equivalent to the pipe's inner diameter for normal pipe flow."
   },
   {
    "name": "DIAMETER",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Hydraulic diameter of the pipe. Equivalent to the pipe's inner diameter for normal pipe flow."
   },
   {
    "name": "DIAMETER",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Hydraulic diameter of the pipe. Equivalent to the pipe's inner diameter for normal pipe flow."
   },
   {
    "name": "DIAMETER",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Hydraulic diameter of the pipe. Equivalent to the pipe's inner diameter for normal pipe flow."
   },
   {
    "name": "DIAMETER",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Hydraulic diameter of the pipe. Equivalent to the pipe's inner diameter for normal pipe flow."
   },
   {
    "name": "DIAMETER",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Hydraulic diameter of the pipe. Equivalent to the pipe's inner diameter for normal pipe flow."
   },
   {
    "name": "DIAMETER",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Hydraulic diameter of the pipe. Equivalent to the pipe's inner diameter for normal pipe flow."
   },
   {
    "name": "DIAMETER",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Hydraulic diameter of the pipe. Equivalent to the pipe's inner diameter for normal pipe flow."
   },
   {
    "name": "DIAMPOWER",
    "type": "RealList",
    "default": "1.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Power of diameter scaling in constant part of droplet entrainment function."
   },
   {
    "name": "DIFFCOEFFMULT",
    "type": "Real",
    "default": "1.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Linear multiplier for modification of the component specific diffusion coefficients given in the wax-table."
   },
   {
    "name": "DIFFUSIVITY",
    "type": "Real",
    "default": "1.0e-16",
    "required": false,
    "unit": "m2/s",
    "desc": "Diffusivity of methane through hydrate shell. For cold flow model: Diffusivity of methane in water."
   },
   {
    "name": "DIRECTION",
    "type": "Symbol",
    "default": "POSITIVE",
    "required": false,
    "unit": "NoUnit",
    "desc": "Allowed direction. Positive direction refers to direction of increasing section number."
   },
   {
    "name": "DISPERSION",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "User Defined (UD) dispersion names."
   },
   {
    "name": "DISPERSION",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "User Defined (UD) dispersion names."
   },
   {
    "name": "DISPERSION",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "User Defined (UD) dispersion names."
   },
   {
    "name": "DISPERSION",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "User Defined (UD) dispersion names."
   },
   {
    "name": "DISPLACEMENTPUMP",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Displacement pump for which the variable is to be plotted."
   },
   {
    "name": "DISPLACEMENTPUMP",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Displacement pump for which the variable is to be plotted."
   },
   {
    "name": "DISPLACEMENTPUMP",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Displacement pump for which the variable is to be plotted."
   },
   {
    "name": "DISSOLPRESS",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "Pa",
    "desc": "Pressures at which the values of DISSOLTDIFF apply. The melting/dissolve table is defined by DISSOLRATE, DISSOLTDIFF and DISSOLPRESS. Linear interpolation between table values. Works only for MODEL=RRR with DISSOLUTION=ON."
   },
   {
    "name": "DISSOLRATE",
    "type": "RealList",
    "default": "1.e+12",
    "required": false,
    "unit": "kg/s-m2",
    "desc": "Maximum melting/diffusion rate. The melting/dissolve table is defined by DISSOLRATE, DISSOLTDIFF and DISSOLPRESS. Linear interpolation between table values. Works only for MODEL=RRR with DISSOLUTION=ON."
   },
   {
    "name": "DISSOLTDIFF",
    "type": "RealList",
    "default": "0.0",
    "required": false,
    "unit": "C",
    "desc": "Difference between dissolution temperature and wax appearance temperature as function of pressure. The melting/dissolve table is defined by DISSOLRATE, DISSOLTDIFF and DISSOLPRESS. Linear interpolation between table values. Works only for MODEL=RRR with DISSOLUTION=ON."
   },
   {
    "name": "DISSOLUTION",
    "type": "Symbol",
    "default": "OFF",
    "required": true,
    "unit": "NoUnit",
    "desc": "Switch for turning on/off dissolution. Only applicable with RRR model."
   },
   {
    "name": "DPRATED",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "bar",
    "desc": "Pump pressure increase at rated conditions."
   },
   {
    "name": "DPRATED",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "bar",
    "desc": "Pump pressure increase at rated conditions."
   },
   {
    "name": "DRIFTFLUX",
    "type": "Symbol",
    "default": "NO",
    "required": false,
    "unit": "NoUnit",
    "desc": "NO: Use OLGA flow model. YES: Forces the gas velocity to be proportional to the liquid velocity, and the keys VELOCITYRATIO and DRIFTVELOCITY become active."
   },
   {
    "name": "DRIFTVELOCITY",
    "type": "Real",
    "default": "0",
    "required": false,
    "unit": "m/s",
    "desc": "DRIFTVELOCITY is a constant slip velocity of the gas. Used when DRIFTFLUX = YES. gas velocity = VELOCITYRATIO times liquid velocity + DRIFTVELOCITY"
   },
   {
    "name": "DRILLINGFLUID",
    "type": "Symbol",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Refer to the drilling fluid defined by the keyword DRILLINGFLUID. Requires access to the Wells module."
   },
   {
    "name": "DRILLINGFLUID",
    "type": "Symbol",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Refer to the drilling fluid defined by the keyword DRILLINGFLUID. Requires access to the Wells module."
   },
   {
    "name": "DROPLETFIELD",
    "type": "Symbol",
    "default": "TRUE",
    "required": false,
    "unit": "NoUnit",
    "desc": "Switch on or off computation of entrainment/deposition of oil/water droplets to/from gas."
   },
   {
    "name": "DTPLOT",
    "type": "Real",
    "default": "0",
    "required": false,
    "unit": "s",
    "desc": "Interval for update of server data."
   },
   {
    "name": "DTPLOT",
    "type": "Real",
    "default": "0",
    "required": false,
    "unit": "s",
    "desc": "Interval for update of server data."
   },
   {
    "name": "ECLIPSEWELL",
    "type": "String",
    "default": "",
    "required": true,
    "unit": "NoUnit",
    "desc": "Name of corresponding well in ECLIPSE. ECLIPSE uses this information to know which wells that are controlled and computed by OLGA."
   },
   {
    "name": "ECOEFF1",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "1/rpm",
    "desc": "Relative change in pump efficiency with pump speed."
   },
   {
    "name": "ECOEFF2",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "1/m3/s",
    "desc": "Relative change in pump efficiency with flow rate."
   },
   {
    "name": "ECOEFF3",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Relative reduction in pump efficiency with gas volume fraction."
   },
   {
    "name": "EFFICIENCY",
    "type": "RealList",
    "default": "0.1",
    "required": false,
    "unit": "-",
    "desc": "The fraction of the drill string power required to cut rock."
   },
   {
    "name": "EFFIMECH",
    "type": "Real",
    "default": "0.7",
    "required": false,
    "unit": "NoUnit",
    "desc": "Mechanical efficiency."
   },
   {
    "name": "EFFIMECH",
    "type": "Real",
    "default": "0.7",
    "required": false,
    "unit": "NoUnit",
    "desc": "Mechanical efficiency."
   },
   {
    "name": "EFFIMECH",
    "type": "Real",
    "default": "0.7",
    "required": false,
    "unit": "NoUnit",
    "desc": "Mechanical efficiency."
   },
   {
    "name": "EFFRATED",
    "type": "Real",
    "default": "0.5",
    "required": false,
    "unit": "NoUnit",
    "desc": "Adiabatic efficiency of pump at rated conditions."
   },
   {
    "name": "ELEVATION",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "End point elevation relative to starting point of the pipe."
   },
   {
    "name": "ENDTIME",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "s",
    "desc": "Simulation end time."
   },
   {
    "name": "ENERGY",
    "type": "Symbol",
    "default": "OFF",
    "required": true,
    "unit": "NoUnit",
    "desc": "Time-step control based on change in energy from one time step to the next."
   },
   {
    "name": "ENERGYFACTOR",
    "type": "Real",
    "default": "0.05",
    "required": false,
    "unit": "NoUnit",
    "desc": "Tuning factor for energy change time-step criterion."
   },
   {
    "name": "ENTRAINMENT",
    "type": "RealList",
    "default": "1.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Tuning coefficient for entrainment rate of liquid droplets in gas"
   },
   {
    "name": "ENTROILGASFACT",
    "type": "Real",
    "default": "1.0",
    "required": false,
    "unit": "NoUnit",
    "desc": ""
   },
   {
    "name": "ENTRWATERGASFACT",
    "type": "Real",
    "default": "1.0",
    "required": false,
    "unit": "NoUnit",
    "desc": ""
   },
   {
    "name": "EQUILIBRIUMMODEL",
    "type": "Symbol",
    "default": "FROZEN",
    "required": true,
    "unit": "NoUnit",
    "desc": "Equilibrium model used in the choke model. FROZEN - No mass transfer. HENRYFAUSKE - Partial equilibrium.  EQUILIBRIUM - Gas/liquid equilibrium."
   },
   {
    "name": "EQUILIBRIUMMODEL",
    "type": "Symbol",
    "default": "FROZEN",
    "required": true,
    "unit": "NoUnit",
    "desc": "Equilibrium model used in the choke model. FROZEN - No mass transfer. HENRYFAUSKE - Partial equilibrium.  EQUILIBRIUM - Gas/liquid equilibrium."
   },
   {
    "name": "EQUILIBRIUMMODEL",
    "type": "Symbol",
    "default": "FROZEN",
    "required": true,
    "unit": "NoUnit",
    "desc": "Equilibrium model used in the choke model. FROZEN - No mass transfer. HENRYFAUSKE - Partial equilibrium.  EQUILIBRIUM - Gas/liquid equilibrium."
   },
   {
    "name": "ESPUMP",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "ESP (Electric submersible pump) for which the variable is to be plotted."
   },
   {
    "name": "ESPUMP",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "ESP (Electric submersible pump) for which the variable is to be plotted."
   },
   {
    "name": "ESPUMP",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "ESP (Electric submersible pump) for which the variable is to be plotted."
   },
   {
    "name": "EXPANSION",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "1/C",
    "desc": "Thermal expansion coefficient of ambient fluid. If HOUTEROPTION is AIR, 3.47E-3 1/K is used. If HOUTEROPTION is WATER, 1.72E-4 1/K is used. Input can either be a single value (constant along bundle length), two values (length-interpolated) or given explicitly for each section."
   },
   {
    "name": "EXPOSE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "NoUnit",
    "desc": "States which keys should be made available as input variables on the OPC server."
   },
   {
    "name": "EXPOSE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "NoUnit",
    "desc": "States which keys should be made available as input variables on the OPC server."
   },
   {
    "name": "EXPOSE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "NoUnit",
    "desc": "States which keys should be made available as input variables on the OPC server."
   },
   {
    "name": "EXPOSE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "NoUnit",
    "desc": "States which keys should be made available as input variables on the OPC server."
   },
   {
    "name": "EXPOSE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "NoUnit",
    "desc": "States which keys should be made available as input variables on the OPC server."
   },
   {
    "name": "EXPOSE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "NoUnit",
    "desc": "States which keys should be made available as input variables on the OPC server."
   },
   {
    "name": "FATTRACTION",
    "type": "Real",
    "default": "50.0",
    "required": false,
    "unit": "mN/m",
    "desc": "Constant adhesion force between hydrate particles."
   },
   {
    "name": "FEEDMASSFLOW",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "kg/s",
    "desc": "Mass rate for each feed (used when mass source is defined). One item per time and feed."
   },
   {
    "name": "FEEDMASSFRACTION",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "-",
    "desc": "Mass fraction of each feed (used when pressure driven source is defined). One item per time and feed."
   },
   {
    "name": "FEEDMASSFRACTION",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "-",
    "desc": "Mass fraction of each feed (used when pressure driven source is defined). One item per time and feed."
   },
   {
    "name": "FEEDMASSFRACTION",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "-",
    "desc": "Mass fraction of each feed (used when pressure driven source is defined). One item per time and feed."
   },
   {
    "name": "FEEDMOLEFLOW",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "kmol/s",
    "desc": "Mole rate for each feed (used when mass source is defined). One item per time and feed."
   },
   {
    "name": "FEEDMOLEFRACTION",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "-",
    "desc": "Mole fraction of each feed (used when pressure driven source is defined). One item per time and feed."
   },
   {
    "name": "FEEDMOLEFRACTION",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "-",
    "desc": "Mole fraction of each feed (used when pressure driven source is defined). One item per time and feed."
   },
   {
    "name": "FEEDMOLEFRACTION",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "-",
    "desc": "Mole fraction of each feed (used when pressure driven source is defined). One item per time and feed."
   },
   {
    "name": "FEEDNAME",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Labels of feeds in the mass source defining the fluid composition. Requires COMPOSITIONAL=ON or BLACKOIL under the OPTIONS keyword."
   },
   {
    "name": "FEEDNAME",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Labels of feeds in the mass source defining the fluid composition. Requires COMPOSITIONAL=ON or BLACKOIL under the OPTIONS keyword."
   },
   {
    "name": "FEEDNAME",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Labels of feeds in the mass source defining the fluid composition. Requires COMPOSITIONAL=ON or BLACKOIL under the OPTIONS keyword."
   },
   {
    "name": "FEEDSTDFLOW",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "Sm3/s",
    "desc": "Volumetric flow rate at standard condition of phase PHASE for each feed specified by FEEDNAME (only for Blackoil model)."
   },
   {
    "name": "FEEDVOLFRACTION",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "-",
    "desc": "Volume fraction of each feed given in FEEDNAME for choke model (only for Blackoil model)."
   },
   {
    "name": "FEEDVOLFRACTION",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "-",
    "desc": "Volume fraction of each feed given in FEEDNAME for choke model (only for Blackoil model)."
   },
   {
    "name": "FEEDVOLFRACTION",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "-",
    "desc": "Volume fraction of each feed given in FEEDNAME for choke model (only for Blackoil model)."
   },
   {
    "name": "FLASHFACT",
    "type": "Real",
    "default": "1.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Factor to increase/reduce/neglect the hydrocarbon mass transfer rate."
   },
   {
    "name": "FLOWDIRECTION",
    "type": "Symbol",
    "default": "POSITIVE",
    "required": true,
    "unit": "NoUnit",
    "desc": "Flow direction through the standing valve. POSITIVE means in the same direction as the flowpath positive direction, NEGATIVE means opposite of the flowpath positive direction. The flow direction of the back pressure valve is opposite of the standing valve."
   },
   {
    "name": "FLOWLAYER",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Flowing layers"
   },
   {
    "name": "FLOWLAYER",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Flowing layers"
   },
   {
    "name": "FLOWLAYER",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Flowing layers"
   },
   {
    "name": "FLOWLAYER",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Flowing layers"
   },
   {
    "name": "FLOWRATED",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "m3/s",
    "desc": "Rated pump flow."
   },
   {
    "name": "FLOWRATED",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "m3/s",
    "desc": "Rated pump flow."
   },
   {
    "name": "FLUID",
    "type": "Symbol",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Label or number of the fluid table to apply for this branch. If a keyword based pvt-file is used, FLUID has to be the LABEL given in the pvt-file, i.e., numbering is not valid for this format."
   },
   {
    "name": "FLUIDOPTION",
    "type": "Symbol",
    "default": "DEFAULT",
    "required": false,
    "unit": "NoUnit",
    "desc": "Method used in the ESPUMP for updating the fluid between the stages."
   },
   {
    "name": "FLUIDTYPE",
    "type": "Symbol",
    "default": "",
    "required": true,
    "unit": "NoUnit",
    "desc": "The phase of the fluid flowing in the single-phase line."
   },
   {
    "name": "FOGEXPONENT",
    "type": "Real",
    "default": "0",
    "required": false,
    "unit": "NoUnit",
    "desc": "FOGEXPONENT is used to adjust the gas-liquid interface friction. The scaling factor for the interfacial friction is equal to the viscosity ratio of the oil phase raised to the power of FOGEXPONENT."
   },
   {
    "name": "FRACPR",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "Pa",
    "desc": "Fracture pressure."
   },
   {
    "name": "FROMPOS",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Start point of distributed upsets."
   },
   {
    "name": "FULLDISPERSION",
    "type": "Symbol",
    "default": "NO",
    "required": false,
    "unit": "NoUnit",
    "desc": "NO: Use OLGA oil/water dispersion model. YES: Force all of oil or water to be dispersed in water or oil depending on inversion point. The inversion point can be adjusted through the WATEROPTIONS keyword."
   },
   {
    "name": "GASCMASSFLOW",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "kg/s",
    "desc": "Gas mass flow rate. For compositional tracking its the flow rate of the gas phase for each component."
   },
   {
    "name": "GASCONSISTENCY",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Consistency factor of gas phase in production fluid."
   },
   {
    "name": "GASDEGRADATION",
    "type": "Symbol",
    "default": "DEFAULT",
    "required": false,
    "unit": "NoUnit",
    "desc": "Gas degradation method. DEFAULT: Use the default fully degraded two-phase curve and two-phase multipliers to determine the two-phase head and torque. DESIGNPRO: Use the DesignPro gas degradation factors. OFF: No gas degradation."
   },
   {
    "name": "GASDENSITY",
    "type": "RealList",
    "default": "1.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Tuning coefficient for gas density"
   },
   {
    "name": "GASENTRAINMENT",
    "type": "Symbol",
    "default": "VOIDINSLUG",
    "required": true,
    "unit": "NoUnit",
    "desc": "Gas entrainment into slug from bubble for breaking/level front in slug tracking. NYDAL: Nydal correlation for entrainment. VOIDINSLUG: Entrainment based on correlation for void in slug."
   },
   {
    "name": "GASEXPONENT",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Exponent of gas phase in production fluid."
   },
   {
    "name": "GASFANNTABLE",
    "type": "Symbol",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Label of Fann table in Fann file, used for gas phase in production fluid."
   },
   {
    "name": "GASFRACEQ",
    "type": "RealList",
    "default": "1.0",
    "required": false,
    "unit": "-",
    "desc": "By default, the equilibrium gas fraction of the total flow is used for the gas flow in the compositional or the Black oil model (GASFRACEQ=1), however the user may specify a fraction of the gas equilibrium flow to be sent into the pipeline."
   },
   {
    "name": "GASFRACTION",
    "type": "RealList",
    "default": "-1.0",
    "required": false,
    "unit": "-",
    "desc": "Gas mass fraction in gas and oil mixture. By default, the gas mass fraction from the PVT table is used for inflow (GASFRACTION=-1). A list of both positive and negative values is not allowed. For outflow, the gas mass fraction can be specified as equal to the gas mass fraction in the source section "
   },
   {
    "name": "GASFRACTION",
    "type": "RealList",
    "default": "-1.0",
    "required": false,
    "unit": "-",
    "desc": "Gas mass fraction in gas and oil mixture. By default, the gas mass fraction from the PVT table is used for inflow (GASFRACTION=-1). A list of both positive and negative values is not allowed. For outflow, the gas mass fraction can be specified as equal to the gas mass fraction in the source section "
   },
   {
    "name": "GASGUESTFRACTION",
    "type": "Real",
    "default": "1",
    "required": false,
    "unit": "-",
    "desc": "Mass fraction of hydrate guest molecules in gas phase"
   },
   {
    "name": "GASINJ",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "Sm3/s/Pa",
    "desc": "Linear injectivity index for gas. Normally given in (Sm3/d/bar). When all the phase-wise overrides are given (GASINJ, OILINJ and WATINJ), the INJIPR correlation is not used."
   },
   {
    "name": "GASLIFTTABLES",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Names of tables (defined in keyword TABLE) that define the curves of a GLV."
   },
   {
    "name": "GASLIFTVALVE",
    "type": "Symbol",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Name of the gas lift valve (defined in the VPC database)."
   },
   {
    "name": "GASPLASTICVISCOSITY",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "N-s/m2",
    "desc": "Plastic viscosity of gas phase in production fluid."
   },
   {
    "name": "GASRHEOLOGYDATA",
    "type": "Symbol",
    "default": "PVT",
    "required": true,
    "unit": "NoUnit",
    "desc": "Option for gas rheology data: PVT = from pvt file, CONSTANT = rheology parameters do not change,  RHEOLOGYTABLE = rheology parameters are from a rheology table, or FANNTABLE = rheology parameters are from Fann table."
   },
   {
    "name": "GASRHEOLOGYMODEL",
    "type": "Symbol",
    "default": "NEWTONIAN",
    "required": true,
    "unit": "NoUnit",
    "desc": "Type of rheology model used for gas phase in production fluid if RHEOLOGYTABLE or FANNTABLE is given."
   },
   {
    "name": "GASRHEOLOGYTABLE",
    "type": "Symbol",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Label of rheology table in rheology file, used for gas phase in production fluid."
   },
   {
    "name": "GASVISC",
    "type": "RealList",
    "default": "1.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Tuning coefficient for gas viscosity"
   },
   {
    "name": "GASVISCOSITY",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "N-s/m2",
    "desc": "Viscosity of gas phase in production fluid."
   },
   {
    "name": "GASYIELDSTRESS",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "Pa",
    "desc": "Yield stress of  gas phase in production fluid."
   },
   {
    "name": "GEOMETRY",
    "type": "Symbol",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Geometry label to where the tool-joint is located."
   },
   {
    "name": "GEOMLOSSFACL",
    "type": "Real",
    "default": "1",
    "required": false,
    "unit": "NoUnit",
    "desc": "Loss tuning factor for left side of upsets."
   },
   {
    "name": "GEOMLOSSFACR",
    "type": "Real",
    "default": "1",
    "required": false,
    "unit": "NoUnit",
    "desc": "Loss tuning factor for right side of upsets."
   },
   {
    "name": "GLOBAL",
    "type": "Symbol",
    "default": "GLOBAL",
    "required": true,
    "unit": "NoUnit",
    "desc": "Hidden key to determine if the keyword has global scope."
   },
   {
    "name": "GLOBALGEOM",
    "type": "Symbol",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Reference to global geometry defined in Geometries"
   },
   {
    "name": "GLR",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "Sm3/Sm3",
    "desc": "Gas/liquid ratio. Alternative to GOR."
   },
   {
    "name": "GLVOPERATION",
    "type": "Symbol",
    "default": "INJOPERATED",
    "required": true,
    "unit": "NoUnit",
    "desc": "For TEMPDEPENDENCY=ON. Specify whether a GLV is operated by injection pressure or production pressure. Used for a temperature dependent GLV."
   },
   {
    "name": "GLYCOLFRACTION",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Glycol concentration in weight-% in a glycol/water mixture. Only used if Inhibitor tracking is not used. If Inhibitor tracking is used, the glycol fraction will be calculated."
   },
   {
    "name": "GOR",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "Sm3/Sm3",
    "desc": "Gas/oil ratio. The GOR should not be larger than 1000 Sm3/Sm3."
   },
   {
    "name": "GORST",
    "type": "RealList",
    "default": "-1.0",
    "required": false,
    "unit": "Sm3/Sm3",
    "desc": "Gas/oil volumetric ratio. By default, GOR from the PVT table is used."
   },
   {
    "name": "GRADPRESSURE",
    "type": "Symbol",
    "default": "OFF",
    "required": true,
    "unit": "NoUnit",
    "desc": "Time-step control based on the first-order derivative of pressure w.r.t. time."
   },
   {
    "name": "GROUGHNESS",
    "type": "Real",
    "default": "1.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Tuning coefficient for roughness from droplets."
   },
   {
    "name": "HAMBIENT",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "W/m2-C",
    "desc": "Mean heat transfer coefficient on outer wall surface. Input can either be a single value (constant along bundle length) or given explicitly for each section."
   },
   {
    "name": "HAMBIENTTABLE",
    "type": "Symbol",
    "default": "",
    "required": false,
    "unit": "W/m2-C",
    "desc": "Table with mean heat transfer coefficient on outer wall surface. Type of table determines the INTERPOLATION used assigning values. If position is outside XVALUE in table, the coefficient is held constant."
   },
   {
    "name": "HAMCONST",
    "type": "Real",
    "default": "1297",
    "required": false,
    "unit": "C",
    "desc": "Constant in Hammerschmidt equation. Note that unit is delta temperature."
   },
   {
    "name": "HAMMERSCHMIDT",
    "type": "Symbol",
    "default": "OFF",
    "required": false,
    "unit": "NoUnit",
    "desc": "Switch for activating the Hammerschmidt formula for computing hydrate temperature curves for different inhibitor concentrations. Can only be used with a single hydrate curve without any specified inhibitor concentration (i.e. INHIBITORCONC=0)."
   },
   {
    "name": "HARDPOROSITY",
    "type": "Real",
    "default": "0.2",
    "required": false,
    "unit": "-",
    "desc": "Lower value of porosity after the given ageing period through AGEINGTIME. Has the following purposes: 1. To calculate change in porosity with time due to ageing. 2. Giving lower limit for porosity in the case of ageing when INSTPOROSITYOPT = MANUAL. When INSTPOROSITYOPT = AUTOMATIC, the lower limit "
   },
   {
    "name": "HEADRATED",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Rated pump head."
   },
   {
    "name": "HEATCAPACITY",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "J/kg-C",
    "desc": "Heat capacity of hydrate particles."
   },
   {
    "name": "HEATEXCHANGER",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "HeatExchanger for which the variable is to be plotted."
   },
   {
    "name": "HEATEXCHANGER",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "HeatExchanger for which the variable is to be plotted."
   },
   {
    "name": "HEATEXCHANGER",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "HeatExchanger for which the variable is to be plotted."
   },
   {
    "name": "HEATFORMATION",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "J/kg",
    "desc": "Heat generated by hydrate formation, or heat consumed by hydrate dissociation."
   },
   {
    "name": "HMININNERWALL",
    "type": "RealList",
    "default": "0.0",
    "required": false,
    "unit": "W/m2-C",
    "desc": "Minimum inner heat transfer coefficient on inner wall surface."
   },
   {
    "name": "HORGRAVTERMS",
    "type": "Symbol",
    "default": "TRUE",
    "required": false,
    "unit": "NoUnit",
    "desc": "Deactivate terms in momentum eq. concerning variations in liquid levels along the pipeline."
   },
   {
    "name": "HOUTEROPTION",
    "type": "Symbol",
    "default": "HGIVEN",
    "required": true,
    "unit": "NoUnit",
    "desc": "Option for ambient heat transfer coefficient."
   },
   {
    "name": "HPMAX",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "W",
    "desc": "Maximum hydraulic horsepower for each single pump in the pump battery."
   },
   {
    "name": "HTEXT",
    "type": "Real",
    "default": "-1",
    "required": false,
    "unit": "s",
    "desc": "External time step limitation. If HTEXT is less than or equal to zero, external timestep limitation is disabled."
   },
   {
    "name": "HYDRATECURVE",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Labels of the HYDRATECURVEs (from Library) that shall be used in this flowpath."
   },
   {
    "name": "HYDRODYNAMIC",
    "type": "Symbol",
    "default": "OFF",
    "required": true,
    "unit": "NoUnit",
    "desc": "Option for initiating hydrodynamic slugs."
   },
   {
    "name": "HYKPID",
    "type": "Integer",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Array element index of HYKPLIST."
   },
   {
    "name": "HYKPID",
    "type": "Integer",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Array element index of HYKPLIST."
   },
   {
    "name": "HYKPID",
    "type": "Integer",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Array element index of HYKPLIST."
   },
   {
    "name": "HYKPID",
    "type": "Integer",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Array element index of HYKPLIST."
   },
   {
    "name": "IDIAMETER",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Inner diameter of external pipe for simple annulus flow. This is used together with ODIAMETER to calculate a hydraulic diameter, see also ODIAMETER."
   },
   {
    "name": "ILLEGALSECTION",
    "type": "Symbol",
    "default": "ON",
    "required": false,
    "unit": "NoUnit",
    "desc": "Specify whether or not slugs are allowed in sections defined by PIPE and SECTION. OFF: Slugs are allowed. Used for sections where illegal sections previously have been switched on. ON: Slugs are not allowed to be generated. Slugs generated elsewhere may move into the section, but are not allowed to "
   },
   {
    "name": "INFO",
    "type": "String",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "General information about the case."
   },
   {
    "name": "INHAMBIENT",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "W/m2-C",
    "desc": "Overall heat transfer coefficient at the inlet of the first pipe in a pipeline section where interpolation is used for overall heat transfer coefficient."
   },
   {
    "name": "INHIBFRACTION",
    "type": "RealList",
    "default": "0.0",
    "required": false,
    "unit": "-",
    "desc": "Mass fraction of inhibitor in the water phase."
   },
   {
    "name": "INHIBFRACTION",
    "type": "RealList",
    "default": "0.0",
    "required": false,
    "unit": "-",
    "desc": "Mass fraction of inhibitor in the water phase."
   },
   {
    "name": "INHIBITOREFFICIENCY",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Corrosion inhibitor (not glycol) efficiency in %. The effect of glycol and corrosion inhibitor (through INHIBITOREFFICIENCY) depends on the model used. For the NORSOK model, the larger of the two resulting reduction factors is used, while for the de Waard models the product of the two factors is use"
   },
   {
    "name": "INHIBITORFILE",
    "type": "String",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Name of file with inhibitor corrections to hydrate equilibrium."
   },
   {
    "name": "INIFLOWDIR",
    "type": "Symbol",
    "default": "POSITIVE",
    "required": false,
    "unit": "NoUnit",
    "desc": "Preprocessor input. Defines whether the initial guess on the flow direction for a branch should be positive or negative. Changing the direction might avoid a crash in the preprocessor or result in a solution closer to the transient steady state solution."
   },
   {
    "name": "ININHIBFRACTION",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "-",
    "desc": "Mass fraction of inhibitor in water phase at the inlet to the first pipe in a pipeline section where interpolation is used."
   },
   {
    "name": "INITBUBBLEVOIDS",
    "type": "RealList",
    "default": "1",
    "required": false,
    "unit": "-",
    "desc": "Void fractions in the slug bubbles."
   },
   {
    "name": "INITENDTIMES",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "s",
    "desc": "End times for slug generation."
   },
   {
    "name": "INITFREQUENCY",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "1/s",
    "desc": "The minimum distance between two consecutive slugs is defined as (bubble vel./INITFREQUENCY). If INITFREQUENCY is not given the minimum distance between two consecutive slugs is set to 10 pipe diameters."
   },
   {
    "name": "INITIALCHOKEPOS",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "-",
    "desc": "Initial recycle choke position"
   },
   {
    "name": "INITIALSPEED",
    "type": "Real",
    "default": "1500",
    "required": false,
    "unit": "rpm",
    "desc": "Initial pump speed"
   },
   {
    "name": "INITLENGTH",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Maximum initial length of hydrodynamic slugs in number of pipe diameters."
   },
   {
    "name": "INITPERIODS",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "s",
    "desc": "Time interval between initiations of consecutive slugs."
   },
   {
    "name": "INITPOROSITY",
    "type": "Real",
    "default": "0.8",
    "required": false,
    "unit": "-",
    "desc": "Initial porosity of deposited wax, used only for describing change in porosity with time due to ageing."
   },
   {
    "name": "INITPOSITIONS",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Labels of section boundaries where slug generation zones are located."
   },
   {
    "name": "INITSLUGVOIDS",
    "type": "RealList",
    "default": "0.0",
    "required": false,
    "unit": "-",
    "desc": "Void fraction in the liquid slug."
   },
   {
    "name": "INITSTARTTIMES",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "s",
    "desc": "Start times for slug generation."
   },
   {
    "name": "INITZONELENGTHS",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "The length of zones where slugs are to be generated."
   },
   {
    "name": "INJIPR",
    "type": "Symbol",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Reference to a keyword that defines the IPR for flow from the wellbore to the reservoir."
   },
   {
    "name": "INJPOSTFRACFACTOR",
    "type": "Real",
    "default": "1.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Multiplier for injection rate when BH pressure is above fracture pressure. If BH pressure has been above fracture pressure this is a multiplier when BH pressure is above INJTHRESHOLD as well."
   },
   {
    "name": "INJPREFRACFACTOR",
    "type": "Real",
    "default": "1.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Multiplier for injection rate when BH pressure is below fracture pressure. If the BH pressure has been above fracture pressure this is a multiplier only below INJTHRESHOLD."
   },
   {
    "name": "INJTHRESHOLD",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "Pa",
    "desc": "Pressure. If BH pressure has been above fracture pressure the injection rate multiplied by the INJPOSTFRACFACTOR will be used when the BH pressure is above INJTHRESHOLD."
   },
   {
    "name": "INLETDIAMETER",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Inlet diameter (= outlet diameter) of the venturi valve."
   },
   {
    "name": "INLETDIAMETER",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Inlet diameter (= outlet diameter) of the venturi valve."
   },
   {
    "name": "INNERDIAM",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Internal upset diameter."
   },
   {
    "name": "INPRESSURE",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "Pa",
    "desc": "Pressure at the inlet to the first pipe in a branch where interpolation is used."
   },
   {
    "name": "INSERTTIME",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "s",
    "desc": "Pig launch time for the time series."
   },
   {
    "name": "INSTEAMFRACTION",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "-",
    "desc": "Fraction of total mass of h2o component in the gas phase inlet to the first pipe in a pipeline section where interpolation is used. The default  is zero mass of h20 component is in the gas phase."
   },
   {
    "name": "INSTPOROSITYOPT",
    "type": "Symbol",
    "default": "AUTOMATIC",
    "required": true,
    "unit": "NoUnit",
    "desc": "Options for calculating instantaneous porosity of deposited wax. MANUAL: A constant value is used, given by WAXPOROSITY. AUTOMATIC: The porosity will be calculated by the internal flow dependent model. The keys MINPOROSITY and MAXPOROSITY are used to determine the minimum and maximum limits for the "
   },
   {
    "name": "INTAMBIENT",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "C",
    "desc": "Ambient temperature at the inlet of the first pipe in a branch where interpolation is used for ambient temperature."
   },
   {
    "name": "INTEMPERATURE",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "C",
    "desc": "Temperature at the inlet to the first pipe in a branch where interpolation is used."
   },
   {
    "name": "INTERPOLATION",
    "type": "Symbol",
    "default": "SECTIONWISE",
    "required": true,
    "unit": "NoUnit",
    "desc": "Type of interpolation used to calculate the ambient temperature and outer heat transfer coefficient. Note that the INTERPOLATION key is not used in TAMBIENTTABLE and HAMBIENTTABLE, as the interpolation is given by the type of table. Also outer heat transfer coefficient is only affected by the INTERP"
   },
   {
    "name": "INTERPOLATION",
    "type": "Symbol",
    "default": "SECTIONWISE",
    "required": true,
    "unit": "NoUnit",
    "desc": "Type of interpolation used to calculate the ambient temperature and outer heat transfer coefficient. Note that the INTERPOLATION key is not used in TAMBIENTTABLE and HAMBIENTTABLE, as the interpolation is given by the type of table. Also outer heat transfer coefficient is only affected by the INTERP"
   },
   {
    "name": "INTERPOLATION",
    "type": "Symbol",
    "default": "SECTIONWISE",
    "required": true,
    "unit": "NoUnit",
    "desc": "Type of interpolation used to calculate the ambient temperature and outer heat transfer coefficient. Note that the INTERPOLATION key is not used in TAMBIENTTABLE and HAMBIENTTABLE, as the interpolation is given by the type of table. Also outer heat transfer coefficient is only affected by the INTERP"
   },
   {
    "name": "INVELOCITY",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "m/s",
    "desc": "Speed of ambient fluid at the inlet of the first pipe in a pipeline section where interpolation is used for speed of ambient fluid."
   },
   {
    "name": "INVOIDFRACTION",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "-",
    "desc": "Void fraction (in-situ) at the inlet to the first pipe in a branch where interpolation is used."
   },
   {
    "name": "INWATERCUT",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "-",
    "desc": "Watercut (in-situ) at the inlet to the first pipe in a branch where interpolation is used."
   },
   {
    "name": "IONICSTRENGTH",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Total ionic strength in Molar (M=mol/l)."
   },
   {
    "name": "ISOTHERMAL",
    "type": "Symbol",
    "default": "YES",
    "required": false,
    "unit": "NoUnit",
    "desc": "Turn on or off isothermal."
   },
   {
    "name": "K1SCALINGFACTOR",
    "type": "Real",
    "default": "1.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Scaling factor for first kinetic reaction coefficient. Suggested value for oil-dominated systems is 0.002, for gas-dominated systems is 1."
   },
   {
    "name": "K2SCALINGFACTOR",
    "type": "Real",
    "default": "1.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Scaling factor for the second reaction coefficient"
   },
   {
    "name": "KB",
    "type": "Real",
    "default": "1",
    "required": false,
    "unit": "NoUnit",
    "desc": "Tuning parameter for birth rate model. The slug birth probability is proportional to KB."
   },
   {
    "name": "KLOSSENTRY",
    "type": "Real",
    "default": "0.01",
    "required": false,
    "unit": "NoUnit",
    "desc": "Loss coefficient for entry cone of a venturi valve. Range from 0 (no loss) to 100."
   },
   {
    "name": "KLOSSENTRY",
    "type": "Real",
    "default": "0.01",
    "required": false,
    "unit": "NoUnit",
    "desc": "Loss coefficient for entry cone of a venturi valve. Range from 0 (no loss) to 100."
   },
   {
    "name": "KLOSSEXIT",
    "type": "Real",
    "default": "0.01",
    "required": false,
    "unit": "NoUnit",
    "desc": "Loss coefficient for exit cone of a venturi valve. Range from 0 (no loss) to 1."
   },
   {
    "name": "KLOSSEXIT",
    "type": "Real",
    "default": "0.01",
    "required": false,
    "unit": "NoUnit",
    "desc": "Loss coefficient for exit cone of a venturi valve. Range from 0 (no loss) to 1."
   },
   {
    "name": "KTAHIGTFAC",
    "type": "RealList",
    "default": "1.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Scaling of the high turbulence parameter for water at the oil-water interface."
   },
   {
    "name": "KTALOWTFAC",
    "type": "RealList",
    "default": "1.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Scaling of the low turbulence parameter for water at the oil-water interface."
   },
   {
    "name": "KTASMTHFAC",
    "type": "RealList",
    "default": "1.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Scaling of the smooth turbulence parameter for water at the oil-water interface."
   },
   {
    "name": "KTBGRAVFAC",
    "type": "RealList",
    "default": "1.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Scaling of the gravity dominated turbulence parameter for oil at the oil-water interface."
   },
   {
    "name": "KTBSMTHFAC",
    "type": "RealList",
    "default": "1.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Scaling of the smooth turbulence parameter for oil at the oil-water interface."
   },
   {
    "name": "KTBWAVYFAC",
    "type": "RealList",
    "default": "1.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Scaling of the wavy turbulence parameter for oil at the oil-water interface."
   },
   {
    "name": "KTGGRAVFAC",
    "type": "RealList",
    "default": "1.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Scaling of the gravity dominated turbulence parameter for gas at the gas-oil interface."
   },
   {
    "name": "KTGSMTHFAC",
    "type": "RealList",
    "default": "1.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Scaling of the smooth turbulence parameter for gas at the gas-oil interface."
   },
   {
    "name": "KTGWAVYFAC",
    "type": "RealList",
    "default": "1.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Scaling of the wavy turbulence parameter for gas at the gas-oil interface."
   },
   {
    "name": "KTHHIGTFAC",
    "type": "RealList",
    "default": "1.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Scaling of the high turbulence parameter for oil at the gas-oil interface."
   },
   {
    "name": "KTHLOWTFAC",
    "type": "RealList",
    "default": "1.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Scaling of the low turbulence parameter for oil at the gas-oil interface."
   },
   {
    "name": "KTHSMTHFAC",
    "type": "RealList",
    "default": "1.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Scaling of the smooth turbulence parameter for oil at the gas-oil interface."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "LAM_GWALLI",
    "type": "RealList",
    "default": "1.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Tuning coefficient for friction factor between gas and wall"
   },
   {
    "name": "LAM_LGI",
    "type": "RealList",
    "default": "1.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Tuning coefficient for interfacial friction factor between liquid and gas"
   },
   {
    "name": "LAM_OWALLI",
    "type": "RealList",
    "default": "1.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Tuning coefficient for friction factor between oil and wall"
   },
   {
    "name": "LAM_WOI",
    "type": "RealList",
    "default": "1.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Tuning coefficient for interfacial friction factor between oil and water"
   },
   {
    "name": "LAM_WWALLI",
    "type": "RealList",
    "default": "1.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Tuning coefficient for friction factor between water and wall"
   },
   {
    "name": "LAUNCHPOSITION",
    "type": "Symbol",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Position for pig launch. The pig is launched downstream of the section boundary closest to the launch position."
   },
   {
    "name": "LAYER",
    "type": "IntegerList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Wall layer numbers for plotting of wall temperatures. Layer no. 1 is the innermost one."
   },
   {
    "name": "LAYER",
    "type": "IntegerList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Wall layer numbers for plotting of wall temperatures. Layer no. 1 is the innermost one."
   },
   {
    "name": "LAYER",
    "type": "IntegerList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Wall layer numbers for plotting of wall temperatures. Layer no. 1 is the innermost one."
   },
   {
    "name": "LAYER",
    "type": "IntegerList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Wall layer numbers for plotting of wall temperatures. Layer no. 1 is the innermost one."
   },
   {
    "name": "LAYER",
    "type": "IntegerList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Wall layer numbers for plotting of wall temperatures. Layer no. 1 is the innermost one."
   },
   {
    "name": "LEAK",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Leak for which the variable is to be plotted."
   },
   {
    "name": "LEAK",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Leak for which the variable is to be plotted."
   },
   {
    "name": "LEAK",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Leak for which the variable is to be plotted."
   },
   {
    "name": "LEAKAGEFACTOR",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "-",
    "desc": "Pig leakage factor. Leakage factor at 0 corresponds to no fluid flowing past pig, and 1.0 corresponds to all fluid flowing past pig. When not given for the hydrate model, the program will calculate the leakage factor from the cross sectional area. Note that this key only influences the pressure indu"
   },
   {
    "name": "LEAKDPCOEF",
    "type": "Real",
    "default": "1E199",
    "required": false,
    "unit": "NoUnit",
    "desc": "Pressure loss coefficient measured by letting the fluid flow past a pig that is fixed to the pipe wall. Note that this key only influences the pressure induced flow from upstream to downstream of the pig."
   },
   {
    "name": "LEAKOPENING",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "-",
    "desc": "Leakage opening relative to pipe cross section area. Note that this key only influences the pressure induced flow from upstream to downstream of the pig."
   },
   {
    "name": "LENGTH",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Length of the pipe."
   },
   {
    "name": "LENGTHFROMNETWORKSTART",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "m",
    "desc": ""
   },
   {
    "name": "LENUPSET",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Length of the upsets."
   },
   {
    "name": "LEVEL",
    "type": "Symbol",
    "default": "OFF",
    "required": true,
    "unit": "NoUnit",
    "desc": "Option for detecting and initiating level slugs."
   },
   {
    "name": "LEVELGRADIENT",
    "type": "Symbol",
    "default": "ON",
    "required": false,
    "unit": "NoUnit",
    "desc": "Determine if level gradients shall be calculated by the steady-state preprocessor"
   },
   {
    "name": "LGRNAME",
    "type": "String",
    "default": "GLOB",
    "required": true,
    "unit": "NoUnit",
    "desc": "Name of Local Grid in ECLIPSE. Use default name (GLOB) if no grid refinement is used."
   },
   {
    "name": "LINE",
    "type": "Symbol",
    "default": "NO",
    "required": true,
    "unit": "NoUnit",
    "desc": "NO: Three-phase flow. YES: Use a single-phase fluid in the flowline."
   },
   {
    "name": "LINEARFRIC",
    "type": "Real",
    "default": "10",
    "required": false,
    "unit": "Ns/m",
    "desc": "Linear friction factor coefficient for fluid friction of fluid film between pig and pipe wall."
   },
   {
    "name": "LIQHCFAC",
    "type": "RealList",
    "default": "1.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Tuning coefficient for liquid hydrocarbon fraction of total hydrocarbon mass (1-Rsg)/(1-RsgRsw). This option will only work with non-compositional modules."
   },
   {
    "name": "LIQUIDVOLUME",
    "type": "Real",
    "default": "-1",
    "required": false,
    "unit": "NoUnit",
    "desc": "Liquid volume in the dome in cubic inches.  By default (-1),  the value is taken from the VPC data base."
   },
   {
    "name": "LOADRATE",
    "type": "Real",
    "default": "-1",
    "required": false,
    "unit": "NoUnit",
    "desc": "Measured loadrate in psig per inch at 800 psig from loadrate test.  By default (-1),  the value is taken from the VPC data base."
   },
   {
    "name": "LOCATION",
    "type": "Symbol",
    "default": "MIDDLE",
    "required": true,
    "unit": "NoUnit",
    "desc": "Location in the wellbore section. MIDDLE if the reservoir pressure at the middle of the section is specified. BOTTOM if the reservoir pressure given is at the bottom of the section."
   },
   {
    "name": "LOGTIMEEND",
    "type": "Real",
    "default": "1.0E+06",
    "required": false,
    "unit": "s",
    "desc": "End time for data logging."
   },
   {
    "name": "LOGTIMESTART",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "s",
    "desc": "Start time for data logging."
   },
   {
    "name": "LSEGMENT",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Section lengths."
   },
   {
    "name": "MASS",
    "type": "Symbol",
    "default": "OFF",
    "required": true,
    "unit": "NoUnit",
    "desc": "Time-step control based on change in mass from one time step to the next."
   },
   {
    "name": "MASS",
    "type": "Symbol",
    "default": "OFF",
    "required": true,
    "unit": "NoUnit",
    "desc": "Time-step control based on change in mass from one time step to the next."
   },
   {
    "name": "MASSFACTOR",
    "type": "Real",
    "default": "0.05",
    "required": false,
    "unit": "NoUnit",
    "desc": "Tuning factor for mass change time-step criterion."
   },
   {
    "name": "MASSFLOW",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "kg/s",
    "desc": "Total mass flow rate for the time series."
   },
   {
    "name": "MASSFLOW",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "kg/s",
    "desc": "Total mass flow rate for the time series."
   },
   {
    "name": "MASSTRANSFER",
    "type": "RealList",
    "default": "1.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Tuning coefficient for mass transfer between gas and oil."
   },
   {
    "name": "MAXCAPACITY",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "m3/s",
    "desc": "Maximum flow capacity."
   },
   {
    "name": "MAXDP",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "Pa",
    "desc": "Maximum pump differential pressure. If specified MAXDP exceeds value given in pump characteristics, value from characteristics will be used."
   },
   {
    "name": "MAXNOSLUGS",
    "type": "Integer",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Max number of slugs allowed in the system, if not given there are no restrictions."
   },
   {
    "name": "MAXPOROSITY",
    "type": "Real",
    "default": "0.8",
    "required": false,
    "unit": "-",
    "desc": "The maximum limit for the calculated porosity is given by this key. Used when INSTPOROSITYOPT=AUTOMATIC. The porosity of new deposits is calculated by OLGA and an volume averaging of the porosity of new and old layers will be performed."
   },
   {
    "name": "MAXPOW",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "W",
    "desc": "Maximum available shaft power per pump."
   },
   {
    "name": "MAXPOWER",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "kW",
    "desc": "Maximum shaft power allowed."
   },
   {
    "name": "MAXPRESSURE",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "Pa",
    "desc": "Maximum pressure for PVT table generated."
   },
   {
    "name": "MAXRECYCLE",
    "type": "Real",
    "default": "30.0",
    "required": false,
    "unit": "kg/s",
    "desc": "Maximum recycle mass flow rate."
   },
   {
    "name": "MAXRECYCLE",
    "type": "Real",
    "default": "30.0",
    "required": false,
    "unit": "kg/s",
    "desc": "Maximum recycle mass flow rate."
   },
   {
    "name": "MAXROUGHNESS",
    "type": "Real",
    "default": "1.0E6",
    "required": false,
    "unit": "m",
    "desc": "Maximum wax layer roughness allowed."
   },
   {
    "name": "MAXRPM",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "rpm",
    "desc": "Maximum RPM."
   },
   {
    "name": "MAXSPEED",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "rpm",
    "desc": "Maximum pump speed."
   },
   {
    "name": "MAXSPEED",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "rpm",
    "desc": "Maximum pump speed."
   },
   {
    "name": "MAXSPEED",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "rpm",
    "desc": "Maximum pump speed."
   },
   {
    "name": "MAXSPEED",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "rpm",
    "desc": "Maximum pump speed."
   },
   {
    "name": "MAXSPEED",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "rpm",
    "desc": "Maximum pump speed."
   },
   {
    "name": "MAXSPEED",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "rpm",
    "desc": "Maximum pump speed."
   },
   {
    "name": "MAXSTEMTRAVEL",
    "type": "Real",
    "default": "-1",
    "required": false,
    "unit": "NoUnit",
    "desc": "Max allowed stem travel in inches. By default (-1),  the value is taken from the VPC data base."
   },
   {
    "name": "MDISSIPATION",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "W",
    "desc": "Mechanical dissipation at nominal speed."
   },
   {
    "name": "MEANDIAMETER",
    "type": "Real",
    "default": "4.0e-5",
    "required": false,
    "unit": "m",
    "desc": "Mean droplet diameter"
   },
   {
    "name": "METHANECONCFILE",
    "type": "String",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "File containing methane concentration in oil."
   },
   {
    "name": "MINCAPACITY",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "m3/s",
    "desc": "Minimum flow capacity."
   },
   {
    "name": "MINPOROSITY",
    "type": "Real",
    "default": "0.2",
    "required": false,
    "unit": "-",
    "desc": "The minimum limit for the calculated porosity is given by this key. Used when INSTPOROSITYOPT=AUTOMATIC. The porosity of new deposits is calculated by OLGA and an volume averaging of the porosity of new and old layers will be performed."
   },
   {
    "name": "MINRECYCLE",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "kg/s",
    "desc": "Minimum recycle mass flow rate."
   },
   {
    "name": "MINRECYCLE",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "kg/s",
    "desc": "Minimum recycle mass flow rate."
   },
   {
    "name": "MINRPM",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "rpm",
    "desc": "Minimum RPM."
   },
   {
    "name": "MINSPEED",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "rpm",
    "desc": "Minimum pump speed."
   },
   {
    "name": "MINSPEED",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "rpm",
    "desc": "Minimum pump speed."
   },
   {
    "name": "MINSPEED",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "rpm",
    "desc": "Minimum pump speed."
   },
   {
    "name": "MINSPEED",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "rpm",
    "desc": "Minimum pump speed."
   },
   {
    "name": "MIXERCHAR",
    "type": "Symbol",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Reference to Flow mixer characteristics."
   },
   {
    "name": "MIXERFILE",
    "type": "String",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "The name of the file containing the Flow mixer characteristics."
   },
   {
    "name": "MIXERVOLUME",
    "type": "Real",
    "default": "1",
    "required": false,
    "unit": "m3",
    "desc": "Volume of Flow mixer."
   },
   {
    "name": "MODEL",
    "type": "Symbol",
    "default": "HYDROVALVE",
    "required": true,
    "unit": "NoUnit",
    "desc": "The valve model option.  HYDROVALVE - Uses OLGA choke model to determine flowrate or pressure drop over the choke. GASSIZING - Use the gas sizing equation for subcritial and critical flow. STANDINGVALVE - The upstream/downstream pressure opens or closes the valve. An optional back pressure valve can"
   },
   {
    "name": "MODEL",
    "type": "Symbol",
    "default": "HYDROVALVE",
    "required": true,
    "unit": "NoUnit",
    "desc": "The valve model option.  HYDROVALVE - Uses OLGA choke model to determine flowrate or pressure drop over the choke. GASSIZING - Use the gas sizing equation for subcritial and critical flow. STANDINGVALVE - The upstream/downstream pressure opens or closes the valve. An optional back pressure valve can"
   },
   {
    "name": "MODEL",
    "type": "Symbol",
    "default": "HYDROVALVE",
    "required": true,
    "unit": "NoUnit",
    "desc": "The valve model option.  HYDROVALVE - Uses OLGA choke model to determine flowrate or pressure drop over the choke. GASSIZING - Use the gas sizing equation for subcritial and critical flow. STANDINGVALVE - The upstream/downstream pressure opens or closes the valve. An optional back pressure valve can"
   },
   {
    "name": "MODEL",
    "type": "Symbol",
    "default": "HYDROVALVE",
    "required": true,
    "unit": "NoUnit",
    "desc": "The valve model option.  HYDROVALVE - Uses OLGA choke model to determine flowrate or pressure drop over the choke. GASSIZING - Use the gas sizing equation for subcritial and critical flow. STANDINGVALVE - The upstream/downstream pressure opens or closes the valve. An optional back pressure valve can"
   },
   {
    "name": "MODEL",
    "type": "Symbol",
    "default": "HYDROVALVE",
    "required": true,
    "unit": "NoUnit",
    "desc": "The valve model option.  HYDROVALVE - Uses OLGA choke model to determine flowrate or pressure drop over the choke. GASSIZING - Use the gas sizing equation for subcritial and critical flow. STANDINGVALVE - The upstream/downstream pressure opens or closes the valve. An optional back pressure valve can"
   },
   {
    "name": "MOLWEIGHT",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "kg/kmol",
    "desc": "Molecular weight of equivalent gas (total flow). By default, the gas density at standard conditions from the PVT table is used to determine the molecular weight."
   },
   {
    "name": "NEARWELLSOURCE",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "NearWellSource for which the variable is to be plotted."
   },
   {
    "name": "NEARWELLSOURCE",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "NearWellSource for which the variable is to be plotted."
   },
   {
    "name": "NEARWELLSOURCE",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "NearWellSource for which the variable is to be plotted."
   },
   {
    "name": "NEGCOEFF",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Loss coefficient when the flow is in negative direction."
   },
   {
    "name": "NEQUIPIPE",
    "type": "Integer",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Total number of pipes represented in the equivalent pipe. The total flow area in the equivalent pipe will correspond to this number of original parallel pipes."
   },
   {
    "name": "NEWSLUGINthe intermittent model routine",
    "type": "Symbol",
    "default": "FALSE",
    "required": false,
    "unit": "NoUnit",
    "desc": ""
   },
   {
    "name": "NNOZZLES",
    "type": "IntegerList",
    "default": "1",
    "required": false,
    "unit": "",
    "desc": "Number of nozzles. A NNOZZLES-DIAMETER list can be given to specify groups of nozzles of different sizes."
   },
   {
    "name": "NOSLUGLOG",
    "type": "Integer",
    "default": "10",
    "required": false,
    "unit": "NoUnit",
    "desc": "Number of slugs to be logged."
   },
   {
    "name": "NPUMPS",
    "type": "Integer",
    "default": "1",
    "required": false,
    "unit": "NoUnit",
    "desc": "Number of pumps in parallel operation"
   },
   {
    "name": "NSEGMENT",
    "type": "Integer",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Number of sections in the pipe."
   },
   {
    "name": "NSTAGES",
    "type": "Integer",
    "default": "1",
    "required": false,
    "unit": "NoUnit",
    "desc": "Number of stages within the ESP"
   },
   {
    "name": "NUMBER",
    "type": "Integer",
    "default": "1",
    "required": false,
    "unit": "NoUnit",
    "desc": "Geometry number"
   },
   {
    "name": "NUMBER",
    "type": "Integer",
    "default": "1",
    "required": false,
    "unit": "NoUnit",
    "desc": "Geometry number"
   },
   {
    "name": "NoUnit",
    "type": "",
    "default": "FromTo",
    "required": false,
    "unit": "R",
    "desc": "RWCAD"
   },
   {
    "name": "NoUnit",
    "type": "",
    "default": "FromTo",
    "required": false,
    "unit": "R",
    "desc": "RWCAD"
   },
   {
    "name": "ODIAMETER",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Outer diameter for internal pipe for simple annulus flow. Zero for internal flow. This is used together with IDIAMETER to calculate a hydraulic diameter which is equal to IDIAMETER - ODIAMETER, instead of DIAMETER."
   },
   {
    "name": "OILCMASSFLOW",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "kg/s",
    "desc": "Oil mass flow rate. For compositional tracking its the flow rate of the oil phase for each component."
   },
   {
    "name": "OILCONSISTENCY",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Consistency factor of oil phase in production fluid."
   },
   {
    "name": "OILDENSITY",
    "type": "RealList",
    "default": "1.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Tuning coefficient for oil density"
   },
   {
    "name": "OILENTRAINMENT",
    "type": "RealList",
    "default": "1.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Tuning coefficient for entrainment rate of oil droplets in gas"
   },
   {
    "name": "OILEXPONENT",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Exponent of oil phase in production fluid."
   },
   {
    "name": "OILFANNTABLE",
    "type": "Symbol",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Label of Fann table in Fann file, used for oil phase in production fluid."
   },
   {
    "name": "OILFRACEQ",
    "type": "RealList",
    "default": "1.0",
    "required": false,
    "unit": "-",
    "desc": "By default, the equilibrium oil fraction of the total flow is used for the oil flow in the compositional or the Black oil model (OILFRACEQ=1), however the user may specify a fraction of the oil equilibrium flow to be sent into the pipeline."
   },
   {
    "name": "OILGUESTFRACTION",
    "type": "Real",
    "default": "0",
    "required": false,
    "unit": "-",
    "desc": "Mass fraction of hydrate guest molecules in oil phase"
   },
   {
    "name": "OILINJ",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "Sm3/s/Pa",
    "desc": "Linear injectivity index for oil. Normally given in (Sm3/d/bar). When all the phase-wise overrides are given (GASINJ, OILINJ and WATINJ), the INJIPR correlation is not used."
   },
   {
    "name": "OILPLASTICVISCOSITY",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "N-s/m2",
    "desc": "Plastic viscosity of oil  phase in production fluid."
   },
   {
    "name": "OILRHEOLOGYDATA",
    "type": "Symbol",
    "default": "PVT",
    "required": true,
    "unit": "NoUnit",
    "desc": "Option for oil rheology data: PVT = from pvt file, CONSTANT = rheology parameters do not change,  RHEOLOGYTABLE = rheology parameters are from a rheology table, or FANNTABLE = rheology parameters are from Fann table."
   },
   {
    "name": "OILRHEOLOGYMODEL",
    "type": "Symbol",
    "default": "NEWTONIAN",
    "required": true,
    "unit": "NoUnit",
    "desc": "Type of rheology model used for oil phase in production fluid if RHEOLOGYTABLE or FANNTABLE is given."
   },
   {
    "name": "OILRHEOLOGYTABLE",
    "type": "Symbol",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Label of rheology table in rheology file, used for oil phase in production fluid."
   },
   {
    "name": "OILVISC",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "N-s/m2",
    "desc": "Measured oil viscosity at a given pressure and temperature."
   },
   {
    "name": "OILVISCOSITY",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "N-s/m2",
    "desc": "Viscosity of oil phase  in production fluid."
   },
   {
    "name": "OILYIELDSTRESS",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "Pa",
    "desc": "Yield stress of oil phase in production fluid."
   },
   {
    "name": "ONECURVEPERSPEED",
    "type": "Symbol",
    "default": "NO",
    "required": true,
    "unit": "NoUnit",
    "desc": "If YES: The input data deviate too much from the pump laws, and one homologous curve is generated per speed. Each curve is interpolated in model speed. Outside the range of the input data the pump laws are used. If NO: the pump is assumed to follow the pump laws, and all curve data is combined in on"
   },
   {
    "name": "ONESUBSEAPUMP",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "OneSubsea pump for which the variable is to be plotted."
   },
   {
    "name": "ONESUBSEAPUMP",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "OneSubsea pump for which the variable is to be plotted."
   },
   {
    "name": "ONESUBSEAPUMP",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "OneSubsea pump for which the variable is to be plotted."
   },
   {
    "name": "OPENING",
    "type": "RealList",
    "default": "1.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Relative openings in the valve opening timetable."
   },
   {
    "name": "OUTERDIAM",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Outer/external upset diameter."
   },
   {
    "name": "OUTHAMBIENT",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "W/m2-C",
    "desc": "Overall heat transfer coefficient at the outlet of the last pipe in a pipeline section where interpolation is used for overall heat transfer coefficient."
   },
   {
    "name": "OUTINHIBFRACTION",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "-",
    "desc": "Mass fraction of inhibitor in water phase at the outlet of the last pipe in a pipeline section where interpolation is used."
   },
   {
    "name": "OUTPRESSURE",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "Pa",
    "desc": "Pressure at the outlet of the last pipe in a branch where interpolation is used"
   },
   {
    "name": "OUTPUT",
    "type": "SymbolList",
    "default": "<None>",
    "required": true,
    "unit": "NoUnit",
    "desc": "Choose visibility for output variable. <None>: Output is only used internally for signal connections. OPC: The output will be visible on the OPC server (if SERVEROPTIONS is specified). FILE: Output is written to the trend plot file."
   },
   {
    "name": "OUTPUTPRECISION",
    "type": "Integer",
    "default": "6",
    "required": false,
    "unit": "NoUnit",
    "desc": "Precision of the output data in trend (.tpl) and profile (.ppl) plot files."
   },
   {
    "name": "OUTSTEAMFRACTION",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "-",
    "desc": "Fraction of total mass of h2o component in the gas phase outlet to the last pipe in a pipeline section where interpolation is used. The default  is zero mass of h20 component is in the gas phase."
   },
   {
    "name": "OUTTAMBIENT",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "C",
    "desc": "Ambient temperature at the outlet of the last pipe in a pipeline section where interpolation is used for ambient temperature."
   },
   {
    "name": "OUTTEMPERATURE",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "C",
    "desc": "Temperature at the outlet of the last pipe in a branch where interpolation is used."
   },
   {
    "name": "OUTVELOCITY",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "m/s",
    "desc": "Speed of ambient fluid at the outlet of the last pipe in a pipeline section where interpolation is used for speed of ambient fluid."
   },
   {
    "name": "OUTVOIDFRACTION",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "-",
    "desc": "Void fraction (in-situ) at the outlet of the last pipe in a branch section where interpolation is used."
   },
   {
    "name": "OUTWATERCUT",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "-",
    "desc": "Watercut (in-situ) at the outlet of the last pipe in a branch section where interpolation is used."
   },
   {
    "name": "OWMODELSLIP",
    "type": "Symbol",
    "default": "OFF",
    "required": false,
    "unit": "NoUnit",
    "desc": "Use slip relation from flow model to combine oil and water momentum equations"
   },
   {
    "name": "PARTICLEBEDFRACTION",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "-",
    "desc": "Ratio between mass of particles deposited on the bed and total mass of particles."
   },
   {
    "name": "PARTICLEFLOW",
    "type": "Symbol",
    "default": "NO",
    "required": true,
    "unit": "NoUnit",
    "desc": "SIMPLE:  Simulate flow of suspended particles. ADVANCED: Simulate particle transport including entrainment and deposition effects."
   },
   {
    "name": "PARTICLEFRACTION",
    "type": "RealList",
    "default": "0.0",
    "required": false,
    "unit": "-",
    "desc": "Mass fraction of solid particles in total mixture. If a PARTICLES keyword is not specified in Library, default values for the density and diameter of the particles are used (see documentation of PARTICLES keyword)."
   },
   {
    "name": "PARTICLEFRACTION",
    "type": "RealList",
    "default": "0.0",
    "required": false,
    "unit": "-",
    "desc": "Mass fraction of solid particles in total mixture. If a PARTICLES keyword is not specified in Library, default values for the density and diameter of the particles are used (see documentation of PARTICLES keyword)."
   },
   {
    "name": "PARTICLEFRACTION",
    "type": "RealList",
    "default": "0.0",
    "required": false,
    "unit": "-",
    "desc": "Mass fraction of solid particles in total mixture. If a PARTICLES keyword is not specified in Library, default values for the density and diameter of the particles are used (see documentation of PARTICLES keyword)."
   },
   {
    "name": "PCO2MAX",
    "type": "Real",
    "default": "1000000",
    "required": false,
    "unit": "Pa",
    "desc": "Maximum CO2 partial pressure in single phase liquid flow."
   },
   {
    "name": "PGWXFORMFAC",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "-",
    "desc": "Pig form factor in the wax breaking force equation. Only available with the wax module. (See the Pig - Model description)"
   },
   {
    "name": "PHASE",
    "type": "Symbol",
    "default": "THREE",
    "required": true,
    "unit": "NoUnit",
    "desc": "Define the number of phases to be simulated. In OLGA 6 the only option is THREE."
   },
   {
    "name": "PHASE",
    "type": "Symbol",
    "default": "THREE",
    "required": true,
    "unit": "NoUnit",
    "desc": "Define the number of phases to be simulated. In OLGA 6 the only option is THREE."
   },
   {
    "name": "PHASE",
    "type": "Symbol",
    "default": "THREE",
    "required": true,
    "unit": "NoUnit",
    "desc": "Define the number of phases to be simulated. In OLGA 6 the only option is THREE."
   },
   {
    "name": "PHASE",
    "type": "Symbol",
    "default": "THREE",
    "required": true,
    "unit": "NoUnit",
    "desc": "Define the number of phases to be simulated. In OLGA 6 the only option is THREE."
   },
   {
    "name": "PHASE",
    "type": "Symbol",
    "default": "THREE",
    "required": true,
    "unit": "NoUnit",
    "desc": "Define the number of phases to be simulated. In OLGA 6 the only option is THREE."
   },
   {
    "name": "PHASE",
    "type": "Symbol",
    "default": "THREE",
    "required": true,
    "unit": "NoUnit",
    "desc": "Define the number of phases to be simulated. In OLGA 6 the only option is THREE."
   },
   {
    "name": "PHASE",
    "type": "Symbol",
    "default": "THREE",
    "required": true,
    "unit": "NoUnit",
    "desc": "Define the number of phases to be simulated. In OLGA 6 the only option is THREE."
   },
   {
    "name": "PHSAT",
    "type": "Symbol",
    "default": "OFF",
    "required": false,
    "unit": "NoUnit",
    "desc": "Whether or not to calculate the pH for condensed water saturated with ion carbonate."
   },
   {
    "name": "PIG",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Pig for which the variable is to be plotted."
   },
   {
    "name": "PIG",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Pig for which the variable is to be plotted."
   },
   {
    "name": "PIG",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Pig for which the variable is to be plotted."
   },
   {
    "name": "PIPE",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Label of pipe(s) for which the wall roughness shall be adjusted."
   },
   {
    "name": "PIPE",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Label of pipe(s) for which the wall roughness shall be adjusted."
   },
   {
    "name": "PIPE",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Label of pipe(s) for which the wall roughness shall be adjusted."
   },
   {
    "name": "PIPE",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Label of pipe(s) for which the wall roughness shall be adjusted."
   },
   {
    "name": "PIPE",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Label of pipe(s) for which the wall roughness shall be adjusted."
   },
   {
    "name": "PIPE",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Label of pipe(s) for which the wall roughness shall be adjusted."
   },
   {
    "name": "PIPE",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Label of pipe(s) for which the wall roughness shall be adjusted."
   },
   {
    "name": "PIPE",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Label of pipe(s) for which the wall roughness shall be adjusted."
   },
   {
    "name": "PIPE",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Label of pipe(s) for which the wall roughness shall be adjusted."
   },
   {
    "name": "PIPE",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Label of pipe(s) for which the wall roughness shall be adjusted."
   },
   {
    "name": "PIPE",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Label of pipe(s) for which the wall roughness shall be adjusted."
   },
   {
    "name": "PIPE",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Label of pipe(s) for which the wall roughness shall be adjusted."
   },
   {
    "name": "PIPE",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Label of pipe(s) for which the wall roughness shall be adjusted."
   },
   {
    "name": "PIPE",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Label of pipe(s) for which the wall roughness shall be adjusted."
   },
   {
    "name": "PIPE",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Label of pipe(s) for which the wall roughness shall be adjusted."
   },
   {
    "name": "PIPE",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Label of pipe(s) for which the wall roughness shall be adjusted."
   },
   {
    "name": "PIPE",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Label of pipe(s) for which the wall roughness shall be adjusted."
   },
   {
    "name": "PIPE",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Label of pipe(s) for which the wall roughness shall be adjusted."
   },
   {
    "name": "PIPE",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Label of pipe(s) for which the wall roughness shall be adjusted."
   },
   {
    "name": "PIPE",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Label of pipe(s) for which the wall roughness shall be adjusted."
   },
   {
    "name": "PIPE",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Label of pipe(s) for which the wall roughness shall be adjusted."
   },
   {
    "name": "PIPE",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Label of pipe(s) for which the wall roughness shall be adjusted."
   },
   {
    "name": "PIPE",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Label of pipe(s) for which the wall roughness shall be adjusted."
   },
   {
    "name": "PIPE",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Label of pipe(s) for which the wall roughness shall be adjusted."
   },
   {
    "name": "PIPE",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Label of pipe(s) for which the wall roughness shall be adjusted."
   },
   {
    "name": "PIPE",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Label of pipe(s) for which the wall roughness shall be adjusted."
   },
   {
    "name": "PIPE",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Label of pipe(s) for which the wall roughness shall be adjusted."
   },
   {
    "name": "PIPE",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Label of pipe(s) for which the wall roughness shall be adjusted."
   },
   {
    "name": "PIPE",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Label of pipe(s) for which the wall roughness shall be adjusted."
   },
   {
    "name": "PIPE",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Label of pipe(s) for which the wall roughness shall be adjusted."
   },
   {
    "name": "PITCH",
    "type": "Symbol",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Pump pitch in mm. A list of predefined pitches is available for each pump model."
   },
   {
    "name": "PORTSIZE",
    "type": "Symbol",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Size of port in units of 1/64 inches."
   },
   {
    "name": "POSCOEFF",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Loss coefficient when the flow is in positive direction."
   },
   {
    "name": "POSITION",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Define the positions of illegal sections. If this option is used, sub-keys PIPE and SECTION should not be used."
   },
   {
    "name": "POSITION",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Define the positions of illegal sections. If this option is used, sub-keys PIPE and SECTION should not be used."
   },
   {
    "name": "POSITION",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Define the positions of illegal sections. If this option is used, sub-keys PIPE and SECTION should not be used."
   },
   {
    "name": "POSITION",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Define the positions of illegal sections. If this option is used, sub-keys PIPE and SECTION should not be used."
   },
   {
    "name": "POSITION",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Define the positions of illegal sections. If this option is used, sub-keys PIPE and SECTION should not be used."
   },
   {
    "name": "POSITION",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Define the positions of illegal sections. If this option is used, sub-keys PIPE and SECTION should not be used."
   },
   {
    "name": "POSITION",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Define the positions of illegal sections. If this option is used, sub-keys PIPE and SECTION should not be used."
   },
   {
    "name": "POSITION",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Define the positions of illegal sections. If this option is used, sub-keys PIPE and SECTION should not be used."
   },
   {
    "name": "POSITION",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Define the positions of illegal sections. If this option is used, sub-keys PIPE and SECTION should not be used."
   },
   {
    "name": "POSITION",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Define the positions of illegal sections. If this option is used, sub-keys PIPE and SECTION should not be used."
   },
   {
    "name": "POSITION",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Define the positions of illegal sections. If this option is used, sub-keys PIPE and SECTION should not be used."
   },
   {
    "name": "POSITION",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Define the positions of illegal sections. If this option is used, sub-keys PIPE and SECTION should not be used."
   },
   {
    "name": "POSITION",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Define the positions of illegal sections. If this option is used, sub-keys PIPE and SECTION should not be used."
   },
   {
    "name": "POSITION",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Define the positions of illegal sections. If this option is used, sub-keys PIPE and SECTION should not be used."
   },
   {
    "name": "POSITION",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Define the positions of illegal sections. If this option is used, sub-keys PIPE and SECTION should not be used."
   },
   {
    "name": "POSITION",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Define the positions of illegal sections. If this option is used, sub-keys PIPE and SECTION should not be used."
   },
   {
    "name": "POSITION",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Define the positions of illegal sections. If this option is used, sub-keys PIPE and SECTION should not be used."
   },
   {
    "name": "POSITION",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Define the positions of illegal sections. If this option is used, sub-keys PIPE and SECTION should not be used."
   },
   {
    "name": "POSITION",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Define the positions of illegal sections. If this option is used, sub-keys PIPE and SECTION should not be used."
   },
   {
    "name": "POSITION",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Define the positions of illegal sections. If this option is used, sub-keys PIPE and SECTION should not be used."
   },
   {
    "name": "POSITION",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Define the positions of illegal sections. If this option is used, sub-keys PIPE and SECTION should not be used."
   },
   {
    "name": "POSITION",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Define the positions of illegal sections. If this option is used, sub-keys PIPE and SECTION should not be used."
   },
   {
    "name": "POSITION",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Define the positions of illegal sections. If this option is used, sub-keys PIPE and SECTION should not be used."
   },
   {
    "name": "POSITION",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Define the positions of illegal sections. If this option is used, sub-keys PIPE and SECTION should not be used."
   },
   {
    "name": "POSITION",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Define the positions of illegal sections. If this option is used, sub-keys PIPE and SECTION should not be used."
   },
   {
    "name": "POSITION",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Define the positions of illegal sections. If this option is used, sub-keys PIPE and SECTION should not be used."
   },
   {
    "name": "POSITION",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Define the positions of illegal sections. If this option is used, sub-keys PIPE and SECTION should not be used."
   },
   {
    "name": "POWERRATED",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "kW",
    "desc": "Rated pump shaft power."
   },
   {
    "name": "PREFACTOR",
    "type": "Real",
    "default": "0.8",
    "required": false,
    "unit": "NoUnit",
    "desc": "Tuning factor for pressure time-step criterion."
   },
   {
    "name": "PREFSPEED",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "rpm",
    "desc": "If given, PREFSPEED defines the nominal pump rotational speed. Else, the nominal speed is taken from the corresponding pump database. A controller for defining the speed (SpeedSig) must be used if PREFSPEED is not given."
   },
   {
    "name": "PREFSPEED",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "rpm",
    "desc": "If given, PREFSPEED defines the nominal pump rotational speed. Else, the nominal speed is taken from the corresponding pump database. A controller for defining the speed (SpeedSig) must be used if PREFSPEED is not given."
   },
   {
    "name": "PREFSPEED",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "rpm",
    "desc": "If given, PREFSPEED defines the nominal pump rotational speed. Else, the nominal speed is taken from the corresponding pump database. A controller for defining the speed (SpeedSig) must be used if PREFSPEED is not given."
   },
   {
    "name": "PRESSOVERRIDE",
    "type": "Real",
    "default": "-5000000",
    "required": false,
    "unit": "Pa",
    "desc": "With PRESSOVERRIDE the limit for the difference between hydrate and section pressure, DPHYD (default -50 bar), can be changed. Such sections are not used when calculating the maximum DPHYD in a branch."
   },
   {
    "name": "PRESSURE",
    "type": "Symbol",
    "default": "OFF",
    "required": true,
    "unit": "NoUnit",
    "desc": "Time-step control based on the second-order derivative of pressure w.r.t. time."
   },
   {
    "name": "PRESSURE",
    "type": "Symbol",
    "default": "OFF",
    "required": true,
    "unit": "NoUnit",
    "desc": "Time-step control based on the second-order derivative of pressure w.r.t. time."
   },
   {
    "name": "PRESSURE",
    "type": "Symbol",
    "default": "OFF",
    "required": true,
    "unit": "NoUnit",
    "desc": "Time-step control based on the second-order derivative of pressure w.r.t. time."
   },
   {
    "name": "PRESSURE",
    "type": "Symbol",
    "default": "OFF",
    "required": true,
    "unit": "NoUnit",
    "desc": "Time-step control based on the second-order derivative of pressure w.r.t. time."
   },
   {
    "name": "PRESSUREBOOST",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Pressure boost for which the variable is to be plotted."
   },
   {
    "name": "PRESSUREBOOST",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Pressure boost for which the variable is to be plotted."
   },
   {
    "name": "PRESSUREBOOST",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Pressure boost for which the variable is to be plotted."
   },
   {
    "name": "PRESSURESETPOINT",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "Pa",
    "desc": "Suction pressure set point controller. The pump speed will regulate to the assigned suction pressure set point. The controller has a dead band given in the pump characteristics."
   },
   {
    "name": "PRINTEQSYSTM",
    "type": "Symbol",
    "default": "OFF",
    "required": false,
    "unit": "NoUnit",
    "desc": "Print equation system for masses to standard output at each time-step."
   },
   {
    "name": "PRINTEQSYSTT",
    "type": "Symbol",
    "default": "OFF",
    "required": false,
    "unit": "NoUnit",
    "desc": "Print equation system for temperature to standard output at each time-step."
   },
   {
    "name": "PRINTEQSYSTUP",
    "type": "Symbol",
    "default": "OFF",
    "required": false,
    "unit": "NoUnit",
    "desc": "Print equation system for momentum and volume to standard output at each time-step."
   },
   {
    "name": "PRODIPR",
    "type": "Symbol",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Reference to a keyword that defines the IPR for flow from the reservoir to the wellbore."
   },
   {
    "name": "PRODPOSTFRACFACTOR",
    "type": "Real",
    "default": "1.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Multiplier for production rate after the reservoir is fractured. Use when the well parameters are given for conditions before the reservoir is fractured."
   },
   {
    "name": "PRODPREFRACFACTOR",
    "type": "Real",
    "default": "1.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Multiplier for production rate before the reservoir is fractured. Used when the well parameters are given for conditions after the reservoir is fractured."
   },
   {
    "name": "PTMAX",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "Pa",
    "desc": "Bubble point pressure from which the CO2 partial pressure for a single phase liquid flow will be calculated."
   },
   {
    "name": "PTRO",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "Pa",
    "desc": "Test rack opening pressure at 60 F."
   },
   {
    "name": "PUMPBATTERY",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Pump battery for which the variable is to be plotted."
   },
   {
    "name": "PUMPBATTERY",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Pump battery for which the variable is to be plotted."
   },
   {
    "name": "PUMPBATTERY",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Pump battery for which the variable is to be plotted."
   },
   {
    "name": "PUMPCHAR",
    "type": "Symbol",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Reference to standard OneSubsea pump characteristics."
   },
   {
    "name": "PUMPFILE",
    "type": "StringList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Name of PUMP file(s). Each file can contain only one pump."
   },
   {
    "name": "PUMPMODEL",
    "type": "Symbol",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Name of the ESP model from the pump database file given in the FILES keyword in Case Definition."
   },
   {
    "name": "QUADRATICFRIC",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "Ns2/m2",
    "desc": "Quadratic friction factor coefficient for fluid friction of fluid film between pig and pipe wall."
   },
   {
    "name": "R",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "For TEMPDEPENDENCY=ON. Geometry factor used for a temperature dependent GLV."
   },
   {
    "name": "RANDOMSEED",
    "type": "Integer",
    "default": "1",
    "required": false,
    "unit": "NoUnit",
    "desc": "Random number generator seed used for slug initiation using the birth rate method."
   },
   {
    "name": "RECDIAMETER",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "m",
    "desc": "Choke diameter for recycle flow."
   },
   {
    "name": "RECDIAMETER",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "m",
    "desc": "Choke diameter for recycle flow."
   },
   {
    "name": "RECOVERY",
    "type": "Symbol",
    "default": "YES",
    "required": true,
    "unit": "NoUnit",
    "desc": "Enable/disable the pressure recovery downstream valve. Only used for HYDROVALVE and STANDINGVALVE. Cv/Cg include recovery and this option will therefore be unavailable when using the TABLE key."
   },
   {
    "name": "RECPHASE",
    "type": "Symbol",
    "default": "MIXTURE",
    "required": false,
    "unit": "NoUnit",
    "desc": "Phase of recycle flow."
   },
   {
    "name": "RECPHASE",
    "type": "Symbol",
    "default": "MIXTURE",
    "required": false,
    "unit": "NoUnit",
    "desc": "Phase of recycle flow."
   },
   {
    "name": "REFPIPE",
    "type": "Symbol",
    "default": "",
    "required": true,
    "unit": "NoUnit",
    "desc": "Pipe label for REFPRESSURE."
   },
   {
    "name": "REFPRESSURE",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "Pa",
    "desc": "Reference pressure used if no pressure boundary condition is used. To be given for one section only."
   },
   {
    "name": "REFSECTION",
    "type": "Integer",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Section number for REFPRESSURE."
   },
   {
    "name": "REFTEMPERATURE",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "C",
    "desc": "For TEMPDEPENDENCY=ON. The temperature for which the gas lift response curve is defined."
   },
   {
    "name": "REHIGH",
    "type": "RealList",
    "default": "3000",
    "required": false,
    "unit": "NoUnit",
    "desc": "Maximum of laminar and turbulent friction factor will be used for Reynold's number higher than REHIGH, and an interpolated value will be used for Re between RELOW and REHIGH. Can be applied on individual sections, pipes and branches."
   },
   {
    "name": "RELOW",
    "type": "RealList",
    "default": "2300",
    "required": false,
    "unit": "NoUnit",
    "desc": "Laminar friction factor will be used for Reynold's number lower than RELOW, and an interpolated value will be used for Re between RELOW and REHIGH. Can be applied on individual sections, pipes and branches."
   },
   {
    "name": "RESBOUNDNAME",
    "type": "String",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Name of boundary in OLGA Rocx."
   },
   {
    "name": "RESERVOIRCONTACT",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "ReservoirContact for which the variable is to be plotted."
   },
   {
    "name": "RESERVOIRCONTACT",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "ReservoirContact for which the variable is to be plotted."
   },
   {
    "name": "RESERVOIRCONTACT",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "ReservoirContact for which the variable is to be plotted."
   },
   {
    "name": "RHEOLOGY",
    "type": "Symbol",
    "default": "OFF",
    "required": true,
    "unit": "NoUnit",
    "desc": "Time-step control based on change in viscosity from one time step to the next."
   },
   {
    "name": "RHEOLOGYFACTOR",
    "type": "Real",
    "default": "0.5",
    "required": false,
    "unit": "NoUnit",
    "desc": "Tuning factor for viscosity change time-step criterion."
   },
   {
    "name": "ROCX",
    "type": "String",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Name of input filename for boundary in OLGA Rocx."
   },
   {
    "name": "ROGST",
    "type": "Real",
    "default": "-1.0",
    "required": false,
    "unit": "kg/Sm3",
    "desc": "Gas density at standard conditions. By default value from PVT table is used."
   },
   {
    "name": "ROLST",
    "type": "Real",
    "default": "-1.0",
    "required": false,
    "unit": "kg/Sm3",
    "desc": "Oil density at standard conditions. By default value from PVT table is used."
   },
   {
    "name": "ROUGHNESS",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Absolute roughness of the pipe wall."
   },
   {
    "name": "ROUGHNESS",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Absolute roughness of the pipe wall."
   },
   {
    "name": "ROUTING",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Name of branches a pig passes from the launch position to trap position. This key is optional. If not given, a pig goes to the branch that has the highest volumetric flowrate out of the node the pig enters. When given, the launch branch name must be the first in the list."
   },
   {
    "name": "SECTION",
    "type": "IntegerList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Section numbers for illegal sections."
   },
   {
    "name": "SECTION",
    "type": "IntegerList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Section numbers for illegal sections."
   },
   {
    "name": "SECTION",
    "type": "IntegerList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Section numbers for illegal sections."
   },
   {
    "name": "SECTION",
    "type": "IntegerList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Section numbers for illegal sections."
   },
   {
    "name": "SECTION",
    "type": "IntegerList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Section numbers for illegal sections."
   },
   {
    "name": "SECTION",
    "type": "IntegerList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Section numbers for illegal sections."
   },
   {
    "name": "SECTION",
    "type": "IntegerList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Section numbers for illegal sections."
   },
   {
    "name": "SECTION",
    "type": "IntegerList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Section numbers for illegal sections."
   },
   {
    "name": "SECTION",
    "type": "IntegerList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Section numbers for illegal sections."
   },
   {
    "name": "SECTION",
    "type": "IntegerList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Section numbers for illegal sections."
   },
   {
    "name": "SECTION",
    "type": "IntegerList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Section numbers for illegal sections."
   },
   {
    "name": "SECTION",
    "type": "IntegerList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Section numbers for illegal sections."
   },
   {
    "name": "SECTION",
    "type": "IntegerList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Section numbers for illegal sections."
   },
   {
    "name": "SECTION",
    "type": "IntegerList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Section numbers for illegal sections."
   },
   {
    "name": "SECTION",
    "type": "IntegerList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Section numbers for illegal sections."
   },
   {
    "name": "SECTION",
    "type": "IntegerList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Section numbers for illegal sections."
   },
   {
    "name": "SECTION",
    "type": "IntegerList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Section numbers for illegal sections."
   },
   {
    "name": "SECTION",
    "type": "IntegerList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Section numbers for illegal sections."
   },
   {
    "name": "SECTIONBOUNDARY",
    "type": "Integer",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Section boundary number of position."
   },
   {
    "name": "SECTIONBOUNDARY",
    "type": "Integer",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Section boundary number of position."
   },
   {
    "name": "SECTIONBOUNDARY",
    "type": "Integer",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Section boundary number of position."
   },
   {
    "name": "SECTIONBOUNDARY",
    "type": "Integer",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Section boundary number of position."
   },
   {
    "name": "SECTIONBOUNDARY",
    "type": "Integer",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Section boundary number of position."
   },
   {
    "name": "SECTIONBOUNDARY",
    "type": "Integer",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Section boundary number of position."
   },
   {
    "name": "SECTIONBOUNDARY",
    "type": "Integer",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Section boundary number of position."
   },
   {
    "name": "SECTIONBOUNDARY",
    "type": "Integer",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Section boundary number of position."
   },
   {
    "name": "SECTIONBOUNDARY",
    "type": "Integer",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Section boundary number of position."
   },
   {
    "name": "SECTIONBOUNDARY",
    "type": "Integer",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Section boundary number of position."
   },
   {
    "name": "SECTIONBOUNDARY",
    "type": "Integer",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Section boundary number of position."
   },
   {
    "name": "SECTIONBOUNDARY",
    "type": "Integer",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Section boundary number of position."
   },
   {
    "name": "SECTIONBOUNDARY",
    "type": "Integer",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Section boundary number of position."
   },
   {
    "name": "SECTIONBOUNDARY",
    "type": "Integer",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Section boundary number of position."
   },
   {
    "name": "SECURITYFACTOR",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Security factor (e.g. 1.2 implies that the min. flow is 120% of surge rate)."
   },
   {
    "name": "SHEARMULTC2",
    "type": "Real",
    "default": "1.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Tuning multiplier for empirical constant C2 in MATZAIN wax deposition model."
   },
   {
    "name": "SHEARMULTC3",
    "type": "Real",
    "default": "1.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Tuning multiplier for empirical constant C3 in MATZAIN wax deposition model."
   },
   {
    "name": "SIGGH",
    "type": "RealList",
    "default": "1.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Tuning coefficient for gas/oil surface tension"
   },
   {
    "name": "SIGGL",
    "type": "RealList",
    "default": "1.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Tuning coefficient for gas/oil and gas/water surface tension"
   },
   {
    "name": "SIGGW",
    "type": "RealList",
    "default": "1.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Tuning coefficient for gas/water surface tension"
   },
   {
    "name": "SIGHW",
    "type": "RealList",
    "default": "1.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Tuning coefficient for oil/water surface tension"
   },
   {
    "name": "SIMPLIFIEDPUMP",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Simplified pump for which the variable is to be plotted."
   },
   {
    "name": "SIMPLIFIEDPUMP",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Simplified pump for which the variable is to be plotted."
   },
   {
    "name": "SIMPLIFIEDPUMP",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Simplified pump for which the variable is to be plotted."
   },
   {
    "name": "SIZE",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "1/64in",
    "desc": "Openings in diameter in the valve opening timetable, traditionally measured in 64ths of an inch. For example, a \"32 bean\" is equivalent to a 1/2-in."
   },
   {
    "name": "SLIPMODEL",
    "type": "Symbol",
    "default": "NOSLIP",
    "required": true,
    "unit": "NoUnit",
    "desc": "Slip model for choke throat. Only used for  HYDROVALVE and STANDINGVALVE."
   },
   {
    "name": "SLIPTYPE",
    "type": "Symbol",
    "default": "FULLSLIP",
    "required": true,
    "unit": "NoUnit",
    "desc": "Slip type between gas, oil and water close to the pig. FULLSLIP: full slip between the phases. NOSLIP: No slip between the phases. LIMITEDSLIP: less slip as the pig approaches a section boundary"
   },
   {
    "name": "SLUGFREQCONST",
    "type": "Real",
    "default": "1",
    "required": false,
    "unit": "NoUnit",
    "desc": "Tuning multiplier for models regulating slug initiation frequency and slug growth. Higher factor increases initiation frequency and favors shorter slugs."
   },
   {
    "name": "SLUGID",
    "type": "IntegerList",
    "default": "0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Unique identity defining a slug or a pig."
   },
   {
    "name": "SLUGID",
    "type": "IntegerList",
    "default": "0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Unique identity defining a slug or a pig."
   },
   {
    "name": "SLUGLENGTHCONST",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Tuning multiplier for length scale in model for slug tail velocity dependence on slug length. Higher factor favors longer slugs. Overrides effect of SLUGFREQCONST on length."
   },
   {
    "name": "SLUGLOGINTERVAL",
    "type": "Real",
    "default": "10.0",
    "required": false,
    "unit": "m",
    "desc": "Length intervals in the list containing the slug length distribution for all slugs that have passed through the log position."
   },
   {
    "name": "SLUGVOID",
    "type": "Symbol",
    "default": "SINTEF",
    "required": true,
    "unit": "NoUnit",
    "desc": "Select correlations for determining gas volume fraction in liquid slugs."
   },
   {
    "name": "SOUND_CFL",
    "type": "Symbol",
    "default": "OFF",
    "required": true,
    "unit": "NoUnit",
    "desc": "Time-step control based on the speed of pressure waves."
   },
   {
    "name": "SOURCE",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Labels of specified sources where the criteria changes will be applied."
   },
   {
    "name": "SOURCE",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Labels of specified sources where the criteria changes will be applied."
   },
   {
    "name": "SOURCE",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Labels of specified sources where the criteria changes will be applied."
   },
   {
    "name": "SOURCE",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Labels of specified sources where the criteria changes will be applied."
   },
   {
    "name": "SOURCETYPE",
    "type": "Symbol",
    "default": "MASS",
    "required": true,
    "unit": "NoUnit",
    "desc": "Type of source."
   },
   {
    "name": "SOVAPHASE",
    "type": "Symbol",
    "default": "",
    "required": true,
    "unit": "NoUnit",
    "desc": "The type of the flow through the pressure driven source. For two or three phase flow, use LIQUID."
   },
   {
    "name": "SPECAPACITY",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "m3/R",
    "desc": "Pump specific volumetric capacity, Qspc."
   },
   {
    "name": "SPEEDR",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "rpm",
    "desc": "Rated pump speed."
   },
   {
    "name": "SPEEDR",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "rpm",
    "desc": "Rated pump speed."
   },
   {
    "name": "SPEEDRATE",
    "type": "Real",
    "default": "0.87266463",
    "required": false,
    "unit": "rad/s2",
    "desc": "Pump speed rate. Input ramp for speed controller."
   },
   {
    "name": "SPEEDSETPOINT",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "rpm",
    "desc": "Speed set point controller. The pump speed will regulate to the assigned speed set point. Note that if the terminal SpeedSetpointSig is connected the speed set point is the pump max speed (shown in the key MAXSPEED)  scaled by SpeedSetpointSig."
   },
   {
    "name": "SPEEDTIME",
    "type": "RealList",
    "default": "0.0",
    "required": false,
    "unit": "s",
    "desc": "Time series for PRESSURESETPOINT, SPEEDSETPOINT and CONTROLMODE. Note that there is a stepwise change in values for the time points."
   },
   {
    "name": "STARTTIME",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "s",
    "desc": "Simulation start time."
   },
   {
    "name": "STATICFORCE",
    "type": "Real",
    "default": "1000.0",
    "required": false,
    "unit": "N",
    "desc": "Force necessary to tear pig loose from the wall."
   },
   {
    "name": "STDFLOWRATE",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "Sm3/s",
    "desc": "Volumetric flow rate at standard conditions."
   },
   {
    "name": "STEADYSTATE",
    "type": "Symbol",
    "default": "ON",
    "required": true,
    "unit": "NoUnit",
    "desc": "Turns off the initial value (steady state) pre-processor or only turn off the temperature calculation in the pre-processor."
   },
   {
    "name": "STEAMFRACTION",
    "type": "RealList",
    "default": "-1.0",
    "required": false,
    "unit": "-",
    "desc": "Fraction of total mass of H2O component in the gas phase. By default (=-1), the mass of H2O component is in the gas phase if the temperature is greater than the saturation temperature, otherwise, the mass of H2O component is distributed between the gas phase and the water phase according to the vapo"
   },
   {
    "name": "STEAMFRACTION",
    "type": "RealList",
    "default": "-1.0",
    "required": false,
    "unit": "-",
    "desc": "Fraction of total mass of H2O component in the gas phase. By default (=-1), the mass of H2O component is in the gas phase if the temperature is greater than the saturation temperature, otherwise, the mass of H2O component is distributed between the gas phase and the water phase according to the vapo"
   },
   {
    "name": "STEAMFRACTION",
    "type": "RealList",
    "default": "-1.0",
    "required": false,
    "unit": "-",
    "desc": "Fraction of total mass of H2O component in the gas phase. By default (=-1), the mass of H2O component is in the gas phase if the temperature is greater than the saturation temperature, otherwise, the mass of H2O component is distributed between the gas phase and the water phase according to the vapo"
   },
   {
    "name": "STROKETIME",
    "type": "Real",
    "default": "10.0",
    "required": false,
    "unit": "s",
    "desc": "Stroke or actuator time. Time required to change valve settings or compressor speed from minimum to maximum value and vice versa."
   },
   {
    "name": "STROKETIME",
    "type": "Real",
    "default": "10.0",
    "required": false,
    "unit": "s",
    "desc": "Stroke or actuator time. Time required to change valve settings or compressor speed from minimum to maximum value and vice versa."
   },
   {
    "name": "STROKETIME",
    "type": "Real",
    "default": "10.0",
    "required": false,
    "unit": "s",
    "desc": "Stroke or actuator time. Time required to change valve settings or compressor speed from minimum to maximum value and vice versa."
   },
   {
    "name": "STRUCTURE",
    "type": "Symbol",
    "default": "SII",
    "required": false,
    "unit": "NoUnit",
    "desc": "Type of hydrate structure. Structure I tends to enclathrate smaller natural gas molecules such as methane, whereas structure II tends to enclathrate larger natural gas molecules such as propane (Sloan and Koh, 2008)"
   },
   {
    "name": "SUBCOOLING",
    "type": "Real",
    "default": "3.611111",
    "required": false,
    "unit": "C",
    "desc": "Subcooling (given as temperature difference) from hydrate equilibrium before nucleation. Default 6.5 F."
   },
   {
    "name": "SURGEVOL_HLQMAX",
    "type": "Real",
    "default": "0",
    "required": false,
    "unit": "m3/d",
    "desc": "Maximum oil drainage rate"
   },
   {
    "name": "SURGEVOL_LTQMAX",
    "type": "Real",
    "default": "0",
    "required": false,
    "unit": "m3/d",
    "desc": "Maximum liquid drainage rate"
   },
   {
    "name": "SURGEVOL_WTQMAX",
    "type": "Real",
    "default": "0",
    "required": false,
    "unit": "m3/d",
    "desc": "Maximum water drainage rate"
   },
   {
    "name": "TABLE",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Label of table for valve characteristics."
   },
   {
    "name": "TABLE",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Label of table for valve characteristics."
   },
   {
    "name": "TABLE",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Label of table for valve characteristics."
   },
   {
    "name": "TABLE",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Label of table for valve characteristics."
   },
   {
    "name": "TABLE",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Label of table for valve characteristics."
   },
   {
    "name": "TAMBIENT",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "C",
    "desc": "Ambient temperature. Input can either be a single value (constant along bundle length) or given explicitly for each section."
   },
   {
    "name": "TAMBIENT",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "C",
    "desc": "Ambient temperature. Input can either be a single value (constant along bundle length) or given explicitly for each section."
   },
   {
    "name": "TAMBIENTSERIES",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "C",
    "desc": "List of reference to TIMESERIES keywords. The value of each time series is scaled with a corresponding factor in TAMBSERIESFACTOR and added as an increment to the temperature defined in TAMBIENT or INTAMBIENT/OUTTAMBIENT."
   },
   {
    "name": "TAMBIENTTABLE",
    "type": "Symbol",
    "default": "",
    "required": false,
    "unit": "C",
    "desc": "Table with ambient temperatures. Type of table determines the INTERPOLATION used assigning values. If position is outside XVALUE in table, the temperature is held constant."
   },
   {
    "name": "TAMBSERIESFACTOR",
    "type": "RealList",
    "default": "1",
    "required": false,
    "unit": "NoUnit",
    "desc": "List of factors to be used to scale ambient temperature time series in TAMBIENTSERIES. Note that this key also introduces the unit of the function."
   },
   {
    "name": "TC_GHFAC",
    "type": "RealList",
    "default": "1.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Scaling of the turbulence parameter for gas at the gas-oil interface."
   },
   {
    "name": "TC_HGFAC",
    "type": "RealList",
    "default": "1.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Scaling of the turbulence parameter for oil at the gas-oil interface."
   },
   {
    "name": "TC_HWFAC",
    "type": "RealList",
    "default": "1.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Scaling of the turbulence parameter for oil at the oil-water interface."
   },
   {
    "name": "TC_WHFAC",
    "type": "RealList",
    "default": "1.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Scaling of the turbulence parameter for water at the oil-water interface."
   },
   {
    "name": "TEMPDEPENDENCY",
    "type": "Symbol",
    "default": "OFF",
    "required": true,
    "unit": "NoUnit",
    "desc": "Specify the temperature dependency of a GLV. OFF: No temperature dependency. ON: Temperature dependency for a nitrogen charged bellow. Sub-keys ALFA, BELLOWPRESSURE, GLVOPERATION, R and REFTEMPERATURE must be specified."
   },
   {
    "name": "TEMPERATURE",
    "type": "Symbol",
    "default": "WALL",
    "required": true,
    "unit": "NoUnit",
    "desc": "Specify the desired temperature calculation option. OFF: No temperature calculation, initial values are used. ADIABATIC: No energy exchange with the walls. Adiabatic flow is assumed. UGIVEN: Total heat transfer coefficient for the pipe-wall is given. No wall temperatures are calculated. WALL: Heat t"
   },
   {
    "name": "TEMPERATURE",
    "type": "Symbol",
    "default": "WALL",
    "required": true,
    "unit": "NoUnit",
    "desc": "Specify the desired temperature calculation option. OFF: No temperature calculation, initial values are used. ADIABATIC: No energy exchange with the walls. Adiabatic flow is assumed. UGIVEN: Total heat transfer coefficient for the pipe-wall is given. No wall temperatures are calculated. WALL: Heat t"
   },
   {
    "name": "TEMPERATURE",
    "type": "Symbol",
    "default": "WALL",
    "required": true,
    "unit": "NoUnit",
    "desc": "Specify the desired temperature calculation option. OFF: No temperature calculation, initial values are used. ADIABATIC: No energy exchange with the walls. Adiabatic flow is assumed. UGIVEN: Total heat transfer coefficient for the pipe-wall is given. No wall temperatures are calculated. WALL: Heat t"
   },
   {
    "name": "TEMPERATURE",
    "type": "Symbol",
    "default": "WALL",
    "required": true,
    "unit": "NoUnit",
    "desc": "Specify the desired temperature calculation option. OFF: No temperature calculation, initial values are used. ADIABATIC: No energy exchange with the walls. Adiabatic flow is assumed. UGIVEN: Total heat transfer coefficient for the pipe-wall is given. No wall temperatures are calculated. WALL: Heat t"
   },
   {
    "name": "TEMPERATURE",
    "type": "Symbol",
    "default": "WALL",
    "required": true,
    "unit": "NoUnit",
    "desc": "Specify the desired temperature calculation option. OFF: No temperature calculation, initial values are used. ADIABATIC: No energy exchange with the walls. Adiabatic flow is assumed. UGIVEN: Total heat transfer coefficient for the pipe-wall is given. No wall temperatures are calculated. WALL: Heat t"
   },
   {
    "name": "TEMPOVERRIDE",
    "type": "Real",
    "default": "-50",
    "required": false,
    "unit": "C",
    "desc": "With TEMPOVERRIDE the limit for the difference between hydrate and section temperature, DTHYD (default -50 C), can be changed. Such sections are not used when calculating the maximum DTHYD in a branch."
   },
   {
    "name": "THERMALPHASEEQ",
    "type": "Symbol",
    "default": "NO",
    "required": true,
    "unit": "NoUnit",
    "desc": "If YES, thermal equilibrium between gas and liquid is assumed, otherwise the gas is expanded isentropical while the liquid is isothermal. Only used in HYDROVALVE. The Henry-Fauske model assues isothermal liquid and isentropic expansion og the gas. This option is therefore inavailable when CRITFLOWMO"
   },
   {
    "name": "THERMALPHASEEQ",
    "type": "Symbol",
    "default": "NO",
    "required": true,
    "unit": "NoUnit",
    "desc": "If YES, thermal equilibrium between gas and liquid is assumed, otherwise the gas is expanded isentropical while the liquid is isothermal. Only used in HYDROVALVE. The Henry-Fauske model assues isothermal liquid and isentropic expansion og the gas. This option is therefore inavailable when CRITFLOWMO"
   },
   {
    "name": "THERMALPHASEEQ",
    "type": "Symbol",
    "default": "NO",
    "required": true,
    "unit": "NoUnit",
    "desc": "If YES, thermal equilibrium between gas and liquid is assumed, otherwise the gas is expanded isentropical while the liquid is isothermal. Only used in HYDROVALVE. The Henry-Fauske model assues isothermal liquid and isentropic expansion og the gas. This option is therefore inavailable when CRITFLOWMO"
   },
   {
    "name": "THROATDIAMETER",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Throat diameter of the venturi valve."
   },
   {
    "name": "THROATDIAMETER",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Throat diameter of the venturi valve."
   },
   {
    "name": "TIME",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "s",
    "desc": "Time series for the SETPOINT key."
   },
   {
    "name": "TIME",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "s",
    "desc": "Time series for the SETPOINT key."
   },
   {
    "name": "TIME",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "s",
    "desc": "Time series for the SETPOINT key."
   },
   {
    "name": "TIME",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "s",
    "desc": "Time series for the SETPOINT key."
   },
   {
    "name": "TIME",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "s",
    "desc": "Time series for the SETPOINT key."
   },
   {
    "name": "TIME",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "s",
    "desc": "Time series for the SETPOINT key."
   },
   {
    "name": "TIME",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "s",
    "desc": "Time series for the SETPOINT key."
   },
   {
    "name": "TIME",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "s",
    "desc": "Time series for the SETPOINT key."
   },
   {
    "name": "TIMESTEPSAFETYFACT",
    "type": "Real",
    "default": "0.8",
    "required": false,
    "unit": "NoUnit",
    "desc": "Factor to control time-step computation."
   },
   {
    "name": "TOPOS",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "End point of distributed upsets."
   },
   {
    "name": "TOPOSITION",
    "type": "Symbol",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Refer to position the leak is targeted to. When this key is used, the following sub-keys cannot be defined: TIME, BACKPRESSURE."
   },
   {
    "name": "TOPPOSITION",
    "type": "Symbol",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Position of the top of the reservoir contact."
   },
   {
    "name": "TOPPRESSURE",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "Pa",
    "desc": "Pressure at the top of the reservoir contact, may vary with TIME."
   },
   {
    "name": "TOPTEMPERATURE",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "C",
    "desc": "Temperature at the top of the reservoir contact, may vary with TIME."
   },
   {
    "name": "TORQMAX",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "Nm",
    "desc": "Maximum motor torque allowed."
   },
   {
    "name": "TORQR",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "Nm",
    "desc": "Rated pump hydraulic torque."
   },
   {
    "name": "TOTALACETICACID",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Sum of acetic acid (CH3COOH) and acetate (CH3COO-) concentration in bulk aqueous phase given in Molar (M = mol/l)."
   },
   {
    "name": "TOTALINHIBFRACTION",
    "type": "RealList",
    "default": "0.0",
    "required": false,
    "unit": "-",
    "desc": "Mass fraction of inhibitor in total water (water phase+water vapor)."
   },
   {
    "name": "TOTALWATERFRACTION",
    "type": "RealList",
    "default": "-1.0",
    "required": false,
    "unit": "-",
    "desc": "Mass fraction of total water in the total source flow mixture. With a value of -1.0 the total water fraction is taken from the fluid table. Either this key or WATERFRACTION can be specified. For outflow, this key is ignored if GASFRACTION<0 (the water fraction in the source section is used)."
   },
   {
    "name": "TOTALWATERFRACTION",
    "type": "RealList",
    "default": "-1.0",
    "required": false,
    "unit": "-",
    "desc": "Mass fraction of total water in the total source flow mixture. With a value of -1.0 the total water fraction is taken from the fluid table. Either this key or WATERFRACTION can be specified. For outflow, this key is ignored if GASFRACTION<0 (the water fraction in the source section is used)."
   },
   {
    "name": "TRACERAGE",
    "type": "RealList",
    "default": "0.0",
    "required": false,
    "unit": "s",
    "desc": "Age of tracer feed in source.One item per time and feed."
   },
   {
    "name": "TRACERFEED",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Tracer label that the tracer type variables are plotted for."
   },
   {
    "name": "TRACERFEED",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Tracer label that the tracer type variables are plotted for."
   },
   {
    "name": "TRACERFEED",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Tracer label that the tracer type variables are plotted for."
   },
   {
    "name": "TRACERFEED",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Tracer label that the tracer type variables are plotted for."
   },
   {
    "name": "TRACERFEED",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Tracer label that the tracer type variables are plotted for."
   },
   {
    "name": "TRACERFEED",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Tracer label that the tracer type variables are plotted for."
   },
   {
    "name": "TRACERFEED",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Tracer label that the tracer type variables are plotted for."
   },
   {
    "name": "TRACERMASSFLOW",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "kg/s",
    "desc": "Mass rate for each tracer feed. One item per time and feed."
   },
   {
    "name": "TRACERRESIDENCETIME",
    "type": "RealList",
    "default": "0.0",
    "required": false,
    "unit": "s",
    "desc": "Residence time of tracer feed in source. One item per time and feed."
   },
   {
    "name": "TRACKSLUG",
    "type": "Symbol",
    "default": "OFF",
    "required": true,
    "unit": "NoUnit",
    "desc": "When turned on the slug in front of the pig is generated and tracked, else no slug is set up in front of the pig. Activating this key requires access to the slugtracking module."
   },
   {
    "name": "TRANSMITTER",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Transmitter for which the variable is to be plotted."
   },
   {
    "name": "TRANSMITTER",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Transmitter for which the variable is to be plotted."
   },
   {
    "name": "TRAPPOSITION",
    "type": "Symbol",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Position for pig trap. The pig is trapped at the boundary closest to the trap position. Trap position is optional and if not given, the pig is removed when it exits through a terminal node."
   },
   {
    "name": "TWOPHASEOPTION",
    "type": "Symbol",
    "default": "CALCMULTIPLIERS",
    "required": true,
    "unit": "NoUnit",
    "desc": "CALCMULTIPLIERS: Calculate two phase multipliers and use default fully degraded head. CALCMULTANDDEGRADEDHEAD: Calculate two phase multipliers and calculate fully degraded head from largest GVF. INTERPOLATEINGVF: Don't use two phase multiplier. Create one curve per GVF and interpolate using model GV"
   },
   {
    "name": "TYPE",
    "type": "Symbol",
    "default": "VERTICALPOINTS",
    "required": true,
    "unit": "NoUnit",
    "desc": "Type of ambient data input. If TYPE = VERTICALPOINTS, ambient heat transfer coefficient, ambient temperature, radiation and emissivity will be linearly interpolated in the vertical axis between AMBIENTDATA definitions. For TYPE = SIMPLEBURIED, only a single AMBIENTDATA can be defined but different a"
   },
   {
    "name": "UDFEED",
    "type": "Symbol",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Labels of User Defined (UD) feeds. The feeds must be defined by the UDFEEDFILE in FILES."
   },
   {
    "name": "UDFEED",
    "type": "Symbol",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Labels of User Defined (UD) feeds. The feeds must be defined by the UDFEEDFILE in FILES."
   },
   {
    "name": "UDGROUP",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "The User defined (UD) group to use"
   },
   {
    "name": "UDGROUP",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "The User defined (UD) group to use"
   },
   {
    "name": "UDPVTFILE",
    "type": "StringList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Name of User Defined (UD) property file (used by the Plug-in module)"
   },
   {
    "name": "UDVARIABLES",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "NoUnit",
    "desc": "List of user-defined variables to be plotted. Write ALL to plot all variables defined in the PlugIn dll."
   },
   {
    "name": "UDVARIABLES",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "NoUnit",
    "desc": "List of user-defined variables to be plotted. Write ALL to plot all variables defined in the PlugIn dll."
   },
   {
    "name": "UPSETDIST",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Distance between upsets."
   },
   {
    "name": "USEDLL",
    "type": "Symbol",
    "default": "NO",
    "required": false,
    "unit": "NoUnit",
    "desc": "NO: The routines embedded in the OLGA executable are used. YES: csmhyddll.dll is used. This dll must exist together with the OLGA executable."
   },
   {
    "name": "USEPHASEMULT",
    "type": "Symbol",
    "default": "YES",
    "required": true,
    "unit": "NoUnit",
    "desc": "If NO: The two phase multiliers will be set to zero, and only the single phase curves will be used. If YES: The two phase multipliers will be used."
   },
   {
    "name": "UVALUE",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "W/m2-C",
    "desc": "Overall heat transfer coefficient given by user based on the inner pipe diameter."
   },
   {
    "name": "VALVE",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Valve for which the variable is to be plotted."
   },
   {
    "name": "VALVE",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Valve for which the variable is to be plotted."
   },
   {
    "name": "VALVE",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Valve for which the variable is to be plotted."
   },
   {
    "name": "VALVEGEOMETRY",
    "type": "Symbol",
    "default": "ORIFICE",
    "required": true,
    "unit": "NoUnit",
    "desc": "Valve geometry used in the choke model. ORIFICE - Orifice type with no spatial extension, vena contracta appears behind the valve. BEAN - Bean type with spatial extension, vena contracta appears inside the valve."
   },
   {
    "name": "VALVEMODEL",
    "type": "Symbol",
    "default": "HYDROVALVE",
    "required": true,
    "unit": "NoUnit",
    "desc": "Valve model."
   },
   {
    "name": "VALVETYPE",
    "type": "Symbol",
    "default": "OLGAVALVE",
    "required": true,
    "unit": "NoUnit",
    "desc": "The general type of valve used for the leak."
   },
   {
    "name": "VARIABLE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "ValueUnitPair",
    "desc": "List of variables to be printed. Units may be specified."
   },
   {
    "name": "VARIABLE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "ValueUnitPair",
    "desc": "List of variables to be printed. Units may be specified."
   },
   {
    "name": "VARIABLE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "ValueUnitPair",
    "desc": "List of variables to be printed. Units may be specified."
   },
   {
    "name": "VARIABLE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "ValueUnitPair",
    "desc": "List of variables to be printed. Units may be specified."
   },
   {
    "name": "VARIABLE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "ValueUnitPair",
    "desc": "List of variables to be printed. Units may be specified."
   },
   {
    "name": "VARIABLE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "ValueUnitPair",
    "desc": "List of variables to be printed. Units may be specified."
   },
   {
    "name": "VARIABLE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "ValueUnitPair",
    "desc": "List of variables to be printed. Units may be specified."
   },
   {
    "name": "VARIABLE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "ValueUnitPair",
    "desc": "List of variables to be printed. Units may be specified."
   },
   {
    "name": "VDISSIPATION",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "W",
    "desc": "Viscous dissipation at nominal speed."
   },
   {
    "name": "VELFRONT",
    "type": "Symbol",
    "default": "OFF",
    "required": true,
    "unit": "NoUnit",
    "desc": "Time-step control based on propagation of velocity change in section from one time step to the next."
   },
   {
    "name": "VELFRONTFACTOR",
    "type": "Real",
    "default": "0.05",
    "required": false,
    "unit": "NoUnit",
    "desc": "Tuning factor for propagation of velocity change time-step criterion."
   },
   {
    "name": "VELOCITY",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "m/s",
    "desc": "Speed of ambient fluid. If HOUTEROPTION is AIR, default is 4 m/s. If HOUTEROPTION is WATER, default is 1 m/s. Input can either be a single value (constant along bundle length), two values (length-interpolated) or given explicitly for each section."
   },
   {
    "name": "VELOCITY",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "m/s",
    "desc": "Speed of ambient fluid. If HOUTEROPTION is AIR, default is 4 m/s. If HOUTEROPTION is WATER, default is 1 m/s. Input can either be a single value (constant along bundle length), two values (length-interpolated) or given explicitly for each section."
   },
   {
    "name": "VELOCITYFACTOR",
    "type": "Real",
    "default": "0.05",
    "required": false,
    "unit": "NoUnit",
    "desc": "Tuning factor for velocity change time-step criterion."
   },
   {
    "name": "VELOCITYRATIO",
    "type": "Real",
    "default": "1",
    "required": false,
    "unit": "NoUnit",
    "desc": "Distribution coefficient for gas velocity. Used when DRIFTFLUX = YES"
   },
   {
    "name": "VELOCITYTABLE",
    "type": "Symbol",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Table with speed in ambient fluid. Type of table determines the INTERPOLATION used assigning values. If position is outside XVALUE in table, the velocity is held constant."
   },
   {
    "name": "VERBOSEMODE",
    "type": "Integer",
    "default": "0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Global flag for level of debug printout"
   },
   {
    "name": "VERBOSETIME",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "s",
    "desc": "Time series for setting given VERBOSEMODE."
   },
   {
    "name": "VISCMETHOD",
    "type": "Symbol",
    "default": "OFF",
    "required": false,
    "unit": "NoUnit",
    "desc": "Viscosity correction method for pump performance. OFF: No correction applied. HI: Hydraulic institute method applied."
   },
   {
    "name": "VISCMETHOD",
    "type": "Symbol",
    "default": "OFF",
    "required": false,
    "unit": "NoUnit",
    "desc": "Viscosity correction method for pump performance. OFF: No correction applied. HI: Hydraulic institute method applied."
   },
   {
    "name": "VISCMULTD",
    "type": "Real",
    "default": "1.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Tuning multiplier for the D parameter in the internal non-newtonian viscosity correlation. Only used when VISCOPTION = RONNINGSEN2000. If these are also specified in the wax-table (see userguide), user-specified values for the multiplier will override those in the wax-table file."
   },
   {
    "name": "VISCMULTE",
    "type": "Real",
    "default": "1.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Tuning multiplier for the E parameter in the internal non-newtonian viscosity correlation. Only used when VISCOPTION = RONNINGSEN2000. If these are also specified in the wax-table (see userguide), user-specified values for the multiplier will override those in the wax-table file."
   },
   {
    "name": "VISCMULTF",
    "type": "Real",
    "default": "1.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Tuning multiplier for the F parameter in the internal non-newtonian viscosity correlation. Only used when VISCOPTION = RONNINGSEN2000. If these are also specified in the wax-table (see userguide), user-specified values for the multiplier will override those in the wax-table file."
   },
   {
    "name": "VISCOPTION",
    "type": "Symbol",
    "default": "RONNINGSEN2000",
    "required": true,
    "unit": "NoUnit",
    "desc": "Option for calculating the wax/oil dispersion viscosity TABULAR: Currently not available. RONNINGSEN2000: Use internal model."
   },
   {
    "name": "VISCOSITY",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "N-s/m2",
    "desc": "Viscosity of ambient fluid. If HOUTEROPTION is AIR, 1.78E-5 N-s/m2 is used. If HOUTEROPTION is WATER, 1.40E-3 N-s/m2 is used. Input can either be a single value (constant along bundle length), two values (length-interpolated) or given explicitly for each section."
   },
   {
    "name": "VISCOSITY",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "N-s/m2",
    "desc": "Viscosity of ambient fluid. If HOUTEROPTION is AIR, 1.78E-5 N-s/m2 is used. If HOUTEROPTION is WATER, 1.40E-3 N-s/m2 is used. Input can either be a single value (constant along bundle length), two values (length-interpolated) or given explicitly for each section."
   },
   {
    "name": "VISMULTIPLIER",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "-",
    "desc": "Ratio of viscosity of wax/oil dispersion to oil viscosity. The viscosity multiplier table is defined by VISMULTIPLIER and WAXVOLFRACTION. Linear interpolation between table values. Currently not available."
   },
   {
    "name": "VOIDFRACTION",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "-",
    "desc": "Initial (in-situ) void fraction in each section."
   },
   {
    "name": "VOIDINOIL",
    "type": "RealList",
    "default": "1.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Scaling of void fraction in oil film"
   },
   {
    "name": "VOIDINWATER",
    "type": "RealList",
    "default": "1.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Scaling of void fraction in water film"
   },
   {
    "name": "VOLERRCORRFACT",
    "type": "Integer",
    "default": "0",
    "required": false,
    "unit": "NoUnit",
    "desc": ""
   },
   {
    "name": "VOLERRFACT",
    "type": "Real",
    "default": "1.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Factor to control volume error corrections."
   },
   {
    "name": "VOLERRLIM",
    "type": "Real",
    "default": "100.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Volume error limit for time-step control. If the local volume error exceeds VOLERRLIM the time-step is reduced."
   },
   {
    "name": "VOLUME",
    "type": "Symbol",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Geometric volume capacity of the pump in cm3. Given by MODEL and PITCH."
   },
   {
    "name": "WALL",
    "type": "Symbol",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Label of the wall used."
   },
   {
    "name": "WALL",
    "type": "Symbol",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Label of the wall used."
   },
   {
    "name": "WALLFORMATION",
    "type": "RealList",
    "default": "0.0",
    "required": false,
    "unit": "kg/m",
    "desc": "The amount of wall initially deposited in each section"
   },
   {
    "name": "WALLFRICTION",
    "type": "Real",
    "default": "1000.0",
    "required": false,
    "unit": "Ns/m",
    "desc": "Factor for wall friction between pig and pipe."
   },
   {
    "name": "WALLROUGHNESSFACT",
    "type": "Real",
    "default": "1.0",
    "required": false,
    "unit": "NoUnit",
    "desc": ""
   },
   {
    "name": "WATERCMASSFLOW",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "kg/s",
    "desc": "Water mass flow rate. For compositional tracking its the flow rate of the water phase for each component."
   },
   {
    "name": "WATERCONSISTENCY",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Consistency factor of water phase in production fluid."
   },
   {
    "name": "WATERCUT",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "-",
    "desc": "Watercut values corresponding to a given viscosity tuning factor (VISCMOD). Used if DISPERSIONVISC=OFF."
   },
   {
    "name": "WATERCUT",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "-",
    "desc": "Watercut values corresponding to a given viscosity tuning factor (VISCMOD). Used if DISPERSIONVISC=OFF."
   },
   {
    "name": "WATERCUT",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "-",
    "desc": "Watercut values corresponding to a given viscosity tuning factor (VISCMOD). Used if DISPERSIONVISC=OFF."
   },
   {
    "name": "WATERDENSITY",
    "type": "RealList",
    "default": "1.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Tuning coefficient for water density"
   },
   {
    "name": "WATERENTRAINMENT",
    "type": "RealList",
    "default": "1.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Tuning coefficient for entrainment rate of water droplets in gas"
   },
   {
    "name": "WATEREXPONENT",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Exponent of water phase in production fluid."
   },
   {
    "name": "WATERFANNTABLE",
    "type": "Symbol",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Label of Fann table in Fann file, used for water phase in production fluid."
   },
   {
    "name": "WATERFRACEQ",
    "type": "RealList",
    "default": "1.0",
    "required": false,
    "unit": "-",
    "desc": "By default, the equilibrium water fraction of the total flow is used for the water flow in the compositional or the Black oil model (WATERFRACEQ=1), however the user may specify a fraction of the water equilibrium to be sent into the pipeline."
   },
   {
    "name": "WATERFRACTION",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "-",
    "desc": "Mass fraction of free water in the total source flow mixture. Either this key or TOTALWATERFRACTION can be specified. For outflow, this key is ignored if GASFRACTION<0 (the water fraction in the source section is used)."
   },
   {
    "name": "WATERFRACTION",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "-",
    "desc": "Mass fraction of free water in the total source flow mixture. Either this key or TOTALWATERFRACTION can be specified. For outflow, this key is ignored if GASFRACTION<0 (the water fraction in the source section is used)."
   },
   {
    "name": "WATERLIMIT",
    "type": "Real",
    "default": "0",
    "required": false,
    "unit": "-",
    "desc": "Hydrates will not form in sections with less water than the waterlimit (default = 0)."
   },
   {
    "name": "WATERPLASTICVISCOSITY",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "N-s/m2",
    "desc": "Plastic viscosity of  water phase in production fluid."
   },
   {
    "name": "WATERRHEOLOGYDATA",
    "type": "Symbol",
    "default": "PVT",
    "required": true,
    "unit": "NoUnit",
    "desc": "Option for water rheology data: PVT = from pvt file, CONSTANT = rheology parameters do not change,  RHEOLOGYTABLE = rheology parameters are from a rheology table, or FANNTABLE = rheology parameters are from Fann table."
   },
   {
    "name": "WATERRHEOLOGYMODEL",
    "type": "Symbol",
    "default": "NEWTONIAN",
    "required": true,
    "unit": "NoUnit",
    "desc": "Type of rheology model used for water phase in production fluid."
   },
   {
    "name": "WATERRHEOLOGYTABLE",
    "type": "Symbol",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Label of rheology table in rheology file, used for water phase in production fluid."
   },
   {
    "name": "WATERVISC",
    "type": "RealList",
    "default": "1.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Tuning coefficient for water viscosity"
   },
   {
    "name": "WATERVISCOSITY",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "N-s/m2",
    "desc": "Viscosity of water phase  in production fluid."
   },
   {
    "name": "WATERYIELDSTRESS",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "Pa",
    "desc": "Yield stress of  water phase in production fluid."
   },
   {
    "name": "WATINJ",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "Sm3/s/Pa",
    "desc": "Linear injectivity index for water. Normally given in (Sm3/d/bar). When all the phase-wise overrides are given (GASINJ, OILINJ and WATINJ), the INJIPR correlation is not used."
   },
   {
    "name": "WAXFRACTION",
    "type": "RealList",
    "default": "1.0",
    "required": false,
    "unit": "-",
    "desc": "Scaling factor for determining the amount of wax forming components relative to HC mixture. The value must be in the range [0,1]. 1 means that the amount of wax forming components is equal to the values from the wax table.  Requires WAXDEPOSITION=ON under the OPTIONS keyword and access to the wax de"
   },
   {
    "name": "WAXFRACTION",
    "type": "RealList",
    "default": "1.0",
    "required": false,
    "unit": "-",
    "desc": "Scaling factor for determining the amount of wax forming components relative to HC mixture. The value must be in the range [0,1]. 1 means that the amount of wax forming components is equal to the values from the wax table.  Requires WAXDEPOSITION=ON under the OPTIONS keyword and access to the wax de"
   },
   {
    "name": "WAXPOROSITY",
    "type": "Real",
    "default": "0.6",
    "required": false,
    "unit": "-",
    "desc": "Porosity of new deposits in wax layer. Used when INSTPOROSITYOPT=MANUAL."
   },
   {
    "name": "WAXROUGHNESS",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "-",
    "desc": "Fraction of wax layer thickness that is interpreted as wax layer roughness (i.e. wall roughness). Limited by MAXROUGHNESS."
   },
   {
    "name": "WAXTABLE",
    "type": "Symbol",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Name of wax table."
   },
   {
    "name": "WAXVOLFRACTION",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "-",
    "desc": "Volume fractions of precipitated wax dispersed in oil.The viscosity multiplier table is defined by VISMULTIPLIER and WAXVOLFRACTION. Linear interpolation between table values. Currently not available."
   },
   {
    "name": "WCWET",
    "type": "Real",
    "default": "30.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Water droplet wall wetting limit. Has to be given as watercut in %. If the liquid film watercut is higher than this value, the water droplets will wet the wall, even if no continuous water film is present. It is only used in the corrosion module to detect if water droplets are wetting the wall. It h"
   },
   {
    "name": "WELLDETAILS",
    "type": "Symbol",
    "default": "NO",
    "required": true,
    "unit": "NoUnit",
    "desc": "Switch telling whether to store trend data for all autogenerated IPR sources within Reservoir contacts."
   },
   {
    "name": "WELLDETAILS",
    "type": "Symbol",
    "default": "NO",
    "required": true,
    "unit": "NoUnit",
    "desc": "Switch telling whether to store trend data for all autogenerated IPR sources within Reservoir contacts."
   },
   {
    "name": "WETFRACTION",
    "type": "RealList",
    "default": "1.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Scaling of fraction of wall wetted by droplets"
   },
   {
    "name": "WGR",
    "type": "RealList",
    "default": "-1.0",
    "required": false,
    "unit": "Sm3/Sm3",
    "desc": "Ratio between water (including water in gas phase) and gas. By default, WGR from the PVT table is used."
   },
   {
    "name": "WGR",
    "type": "RealList",
    "default": "-1.0",
    "required": false,
    "unit": "Sm3/Sm3",
    "desc": "Ratio between water (including water in gas phase) and gas. By default, WGR from the PVT table is used."
   },
   {
    "name": "WPPLASTVISC",
    "type": "Real",
    "default": "-1",
    "required": false,
    "unit": "N-s/m2",
    "desc": "Plastic viscosity of wax plug in front of pig. The wax plug is assumed to exhibit Bingham fluid behavior. -1 implies using internal model for estimating the plastic viscosity.  Only available with the wax module. (See the Pig - Model description)"
   },
   {
    "name": "WPPOROSITY",
    "type": "Real",
    "default": "-1",
    "required": false,
    "unit": "-",
    "desc": "Porosity of wax plug in front of pig. Used for wax plug friction calculation. Default value -1 implies that the porosity of the wax wall layer is used for the wax plug. A value = 1 implies that no wax plug friction will be applied. Only available with the wax module. (See the Pig - Model description"
   },
   {
    "name": "WPYIELDSTRESS",
    "type": "Real",
    "default": "-1",
    "required": false,
    "unit": "Pa",
    "desc": "Yield stress of wax plug in front of pig. The wax plug is assumed to exhibit Bingham fluid behavior. -1 implies using internal model for estimating the yield stress. Only available with the wax module. (See the Pig - Model description)"
   },
   {
    "name": "WXBRFCOEF",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "-",
    "desc": "Coefficient C in the wax breaking force equation. Only available with the wax module. (See the Pig - Model description)"
   },
   {
    "name": "WXRMEFF",
    "type": "Real",
    "default": "1.0",
    "required": false,
    "unit": "-",
    "desc": "Wax removal efficiency. Only available with the wax module. (See the Pig - Model description)"
   },
   {
    "name": "WXYIELDSTR",
    "type": "Real",
    "default": "-1",
    "required": false,
    "unit": "Pa",
    "desc": "Yield stress of wax layer on the wall.   -1 implies that the internal yieldstress correlation is used. Only available with the wax module. (See the Pig - Model description)"
   },
   {
    "name": "XEND",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "x-coordinate of the pipe end."
   },
   {
    "name": "XSTART",
    "type": "Real",
    "default": "0",
    "required": false,
    "unit": "m",
    "desc": "x-coordinate of the starting point of the geometry"
   },
   {
    "name": "YEND",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "y-coordinate of the pipe end."
   },
   {
    "name": "YSTART",
    "type": "Real",
    "default": "0",
    "required": false,
    "unit": "m",
    "desc": "y-coordinate of the starting point of the geometry"
   },
   {
    "name": "ZEND",
    "type": "Real",
    "default": "0",
    "required": false,
    "unit": "m",
    "desc": "z-coordinate of the pipe end."
   },
   {
    "name": "ZSTART",
    "type": "Real",
    "default": "0",
    "required": false,
    "unit": "m",
    "desc": "z-coordinate of the starting point of the geometry"
   },
   {
    "name": "s",
    "type": "",
    "default": "AnyValue",
    "required": false,
    "unit": "R",
    "desc": "RWCAD"
   }
  ]
 },
 "FluidBundle": {
  "olgaBlock": "FluidBundle",
  "cfBlock": "fluid",
  "count": 50,
  "keywords": [
   {
    "name": "ABSPOSITION",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Position where the variable will be plotted. Absolute position. Distance from bundle start position"
   },
   {
    "name": "ABSPOSITION",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Position where the variable will be plotted. Absolute position. Distance from bundle start position"
   },
   {
    "name": "CAPACITY",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "J/kg-C",
    "desc": "Heat capacity of ambient fluid. If HOUTEROPTION is AIR, 1005 J/KG-K is used. If HOUTEROPTION is WATER, 3978 J/KG-K is used. Input can either be a single value (constant along bundle length), two values (length-interpolated) or given explicitly for each section."
   },
   {
    "name": "CONDUCTIVITY",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "W/m-C",
    "desc": "Thermal conductivity of ambient fluid. If HOUTEROPTION is AIR, 0.0251 W/mK is used. If HOUTEROPTION is WATER, 0.587 W/mK is used. Input can either be a single value (constant along bundle length), two values (length-interpolated) or given explicitly for each section."
   },
   {
    "name": "DENSITY",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "kg/m3",
    "desc": "Density of ambient fluid. If HOUTEROPTION is AIR, 1.217 kg/m3 is used. If HOUTEROPTION is WATER, 1028.4 kg/m3 is used. Input can either be a single value (constant along bundle length), two values (length-interpolated) or given explicitly for each section."
   },
   {
    "name": "DTPLOT",
    "type": "Real",
    "default": "0",
    "required": false,
    "unit": "s",
    "desc": "Interval for update of server data."
   },
   {
    "name": "EMISSIVITY",
    "type": "Real",
    "default": "0",
    "required": false,
    "unit": "-",
    "desc": "The emissivity is a measure of the ability of a material to emit heat by radiation. It is given as the ratio of energy radiated by a particular material to energy radiated by a black body at the same temperature."
   },
   {
    "name": "EXPANSION",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "1/C",
    "desc": "Thermal expansion coefficient of ambient fluid. If HOUTEROPTION is AIR, 3.47E-3 1/K is used. If HOUTEROPTION is WATER, 1.72E-4 1/K is used. Input can either be a single value (constant along bundle length), two values (length-interpolated) or given explicitly for each section."
   },
   {
    "name": "FLOWPATH",
    "type": "Symbol",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Label of a FLOWPATH that resides inside the BUNDLE."
   },
   {
    "name": "FLUIDBUNDLE",
    "type": "Symbol",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Label of a bundle that resides inside the BUNDLE."
   },
   {
    "name": "FROM",
    "type": "Symbol",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Label of the POSITION on the FLOWPATH where it enters the BUNDLE."
   },
   {
    "name": "HAMBIENT",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "W/m2-C",
    "desc": "Mean heat transfer coefficient on outer wall surface. Input can either be a single value (constant along bundle length) or given explicitly for each section."
   },
   {
    "name": "HAMBIENTTABLE",
    "type": "Symbol",
    "default": "",
    "required": false,
    "unit": "W/m2-C",
    "desc": "Table with mean heat transfer coefficient on outer wall surface. Type of table determines the INTERPOLATION used assigning values. If position is outside XVALUE in table, the coefficient is held constant."
   },
   {
    "name": "HOUTEROPTION",
    "type": "Symbol",
    "default": "HGIVEN",
    "required": true,
    "unit": "NoUnit",
    "desc": "Option for ambient heat transfer coefficient."
   },
   {
    "name": "INHAMBIENT",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "W/m2-C",
    "desc": "Overall heat transfer coefficient at the inlet of the first pipe in a pipeline section where interpolation is used for overall heat transfer coefficient."
   },
   {
    "name": "INTAMBIENT",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "C",
    "desc": "Ambient temperature at the inlet of the first pipe in a branch where interpolation is used for ambient temperature."
   },
   {
    "name": "INTERPOLATION",
    "type": "Symbol",
    "default": "SECTIONWISE",
    "required": true,
    "unit": "NoUnit",
    "desc": "Type of interpolation used to calculate the ambient temperature and outer heat transfer coefficient. Note that the INTERPOLATION key is not used in TAMBIENTTABLE and HAMBIENTTABLE, as the interpolation is given by the type of table. Also outer heat transfer coefficient is only affected by the INTERP"
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "LINE",
    "type": "Symbol",
    "default": "NO",
    "required": true,
    "unit": "NoUnit",
    "desc": "NO: Three-phase flow. YES: Use a single-phase fluid in the flowline."
   },
   {
    "name": "OUTERHVALUE",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "W/m2-C",
    "desc": "Heat transfer coefficient at the wall surface of a branch to the bulk fluid in the carrier line. Forced/free convection will be applied if this key is not defined."
   },
   {
    "name": "OUTHAMBIENT",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "W/m2-C",
    "desc": "Overall heat transfer coefficient at the outlet of the last pipe in a pipeline section where interpolation is used for overall heat transfer coefficient."
   },
   {
    "name": "OUTTAMBIENT",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "C",
    "desc": "Ambient temperature at the outlet of the last pipe in a pipeline section where interpolation is used for ambient temperature."
   },
   {
    "name": "RADIATION",
    "type": "RealList",
    "default": "0",
    "required": false,
    "unit": "W/m2",
    "desc": "Heat flux into solid due to external radiation."
   },
   {
    "name": "RADIATIONSERIES",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "W/m2",
    "desc": "List of reference to TIMESERIES keywords. The value of each time series is scaled with a corresponding factor in RADIATIONSERIESFACTOR and added to the heat flux defined in RADIATION."
   },
   {
    "name": "SECTIONNUMBER",
    "type": "IntegerList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Section numbers in bundle definition where the variables will be plotted."
   },
   {
    "name": "SECTIONNUMBER",
    "type": "IntegerList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Section numbers in bundle definition where the variables will be plotted."
   },
   {
    "name": "SOILSURFACELEVEL",
    "type": "Real",
    "default": "0",
    "required": false,
    "unit": "m",
    "desc": "Vertical level that defines the surface of the soil."
   },
   {
    "name": "SOILTEMPERATURE",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "C",
    "desc": "Temperature at SOILTEMPLEVEL (or lowest vertical position of cross section.)"
   },
   {
    "name": "SOILTEMPLEVEL",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Vertical level where the soil temperature is given. If this key is not used, the lowest vertical position of the cross section is used."
   },
   {
    "name": "SOILVERTBOUND",
    "type": "Symbol",
    "default": "NOFLUX",
    "required": true,
    "unit": "NoUnit",
    "desc": "Ambient conditions for boundaries between SOILSURFACELEVEL and SOILTEMPLEVEL. When NOFLUX is used, there is no heat flow across external boundaries. For FIXEDTEMP, the temperature is determined by SOILTEMPERATURE. FIXEDTEMP is always used for boundaries at or below SOILTEMPLEVEL."
   },
   {
    "name": "TAMBIENT",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "C",
    "desc": "Ambient temperature. Input can either be a single value (constant along bundle length) or given explicitly for each section."
   },
   {
    "name": "TAMBIENTSERIES",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "C",
    "desc": "List of reference to TIMESERIES keywords. The value of each time series is scaled with a corresponding factor in TAMBSERIESFACTOR and added as an increment to the temperature defined in TAMBIENT or INTAMBIENT/OUTTAMBIENT."
   },
   {
    "name": "TAMBIENTTABLE",
    "type": "Symbol",
    "default": "",
    "required": false,
    "unit": "C",
    "desc": "Table with ambient temperatures. Type of table determines the INTERPOLATION used assigning values. If position is outside XVALUE in table, the temperature is held constant."
   },
   {
    "name": "TAMBSERIESFACTOR",
    "type": "RealList",
    "default": "1",
    "required": false,
    "unit": "NoUnit",
    "desc": "List of factors to be used to scale ambient temperature time series in TAMBIENTSERIES. Note that this key also introduces the unit of the function."
   },
   {
    "name": "TO",
    "type": "Symbol",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Label of the POSITION on the FLOWPATH where it exits the BUNDLE."
   },
   {
    "name": "TYPE",
    "type": "Symbol",
    "default": "VERTICALPOINTS",
    "required": true,
    "unit": "NoUnit",
    "desc": "Type of ambient data input. If TYPE = VERTICALPOINTS, ambient heat transfer coefficient, ambient temperature, radiation and emissivity will be linearly interpolated in the vertical axis between AMBIENTDATA definitions. For TYPE = SIMPLEBURIED, only a single AMBIENTDATA can be defined but different a"
   },
   {
    "name": "VARIABLE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "ValueUnitPair",
    "desc": "List of variables to be printed. Units may be specified."
   },
   {
    "name": "VARIABLE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "ValueUnitPair",
    "desc": "List of variables to be printed. Units may be specified."
   },
   {
    "name": "VARIABLE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "ValueUnitPair",
    "desc": "List of variables to be printed. Units may be specified."
   },
   {
    "name": "VELOCITY",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "m/s",
    "desc": "Speed of ambient fluid. If HOUTEROPTION is AIR, default is 4 m/s. If HOUTEROPTION is WATER, default is 1 m/s. Input can either be a single value (constant along bundle length), two values (length-interpolated) or given explicitly for each section."
   },
   {
    "name": "VERTPOS",
    "type": "Real",
    "default": "0",
    "required": false,
    "unit": "m",
    "desc": "Vertical position of given ambient conditions."
   },
   {
    "name": "VISCOSITY",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "N-s/m2",
    "desc": "Viscosity of ambient fluid. If HOUTEROPTION is AIR, 1.78E-5 N-s/m2 is used. If HOUTEROPTION is WATER, 1.40E-3 N-s/m2 is used. Input can either be a single value (constant along bundle length), two values (length-interpolated) or given explicitly for each section."
   },
   {
    "name": "XOFFSET",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "m",
    "desc": "The component's displacement along the x-axis relative to the center of the bundle."
   },
   {
    "name": "XPOS",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "List of X coordinates where the variables are plotted"
   },
   {
    "name": "XPOS",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "List of X coordinates where the variables are plotted"
   },
   {
    "name": "XPOS",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "List of X coordinates where the variables are plotted"
   },
   {
    "name": "YOFFSET",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "m",
    "desc": "The component's displacement along the y-axis relative to the center of the bundle."
   },
   {
    "name": "YPOS",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "List of Y coordinates where the variables are plotted"
   },
   {
    "name": "YPOS",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "List of Y coordinates where the variables are plotted"
   },
   {
    "name": "YPOS",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "List of Y coordinates where the variables are plotted"
   }
  ]
 },
 "GlobalGeom": {
  "olgaBlock": "GlobalGeom",
  "cfBlock": null,
  "count": 20,
  "keywords": [
   {
    "name": "AREA",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "m2",
    "desc": "Total cross-sectional flow area in case of equivalent pipes. Equivalent pipe means one single pipe representing a number of equal parallel pipes with a correct total flow area."
   },
   {
    "name": "DIAMETER",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Hydraulic diameter of the pipe. Equivalent to the pipe's inner diameter for normal pipe flow."
   },
   {
    "name": "ELEVATION",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "End point elevation relative to starting point of the pipe."
   },
   {
    "name": "IDIAMETER",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Inner diameter of external pipe for simple annulus flow. This is used together with ODIAMETER to calculate a hydraulic diameter, see also ODIAMETER."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "LENGTH",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Length of the pipe."
   },
   {
    "name": "LSEGMENT",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Section lengths."
   },
   {
    "name": "NEQUIPIPE",
    "type": "Integer",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Total number of pipes represented in the equivalent pipe. The total flow area in the equivalent pipe will correspond to this number of original parallel pipes."
   },
   {
    "name": "NSEGMENT",
    "type": "Integer",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Number of sections in the pipe."
   },
   {
    "name": "NUMBER",
    "type": "Integer",
    "default": "1",
    "required": false,
    "unit": "NoUnit",
    "desc": "Geometry number"
   },
   {
    "name": "ODIAMETER",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Outer diameter for internal pipe for simple annulus flow. Zero for internal flow. This is used together with IDIAMETER to calculate a hydraulic diameter which is equal to IDIAMETER - ODIAMETER, instead of DIAMETER."
   },
   {
    "name": "ROUGHNESS",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Absolute roughness of the pipe wall."
   },
   {
    "name": "WALL",
    "type": "Symbol",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Label of the wall used."
   },
   {
    "name": "XEND",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "x-coordinate of the pipe end."
   },
   {
    "name": "XSTART",
    "type": "Real",
    "default": "0",
    "required": false,
    "unit": "m",
    "desc": "x-coordinate of the starting point of the geometry"
   },
   {
    "name": "YEND",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "y-coordinate of the pipe end."
   },
   {
    "name": "YSTART",
    "type": "Real",
    "default": "0",
    "required": false,
    "unit": "m",
    "desc": "y-coordinate of the starting point of the geometry"
   },
   {
    "name": "ZEND",
    "type": "Real",
    "default": "0",
    "required": false,
    "unit": "m",
    "desc": "z-coordinate of the pipe end."
   },
   {
    "name": "ZSTART",
    "type": "Real",
    "default": "0",
    "required": false,
    "unit": "m",
    "desc": "z-coordinate of the starting point of the geometry"
   }
  ]
 },
 "JetPump": {
  "olgaBlock": "JetPump",
  "cfBlock": "jetPump",
  "count": 21,
  "keywords": [
   {
    "name": "DINLET",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Diameter at the inlet of the power branch"
   },
   {
    "name": "DNOZZLE",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Diameter of the nozzle"
   },
   {
    "name": "DOUTLET",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Diameter at the outlet of the diffuser"
   },
   {
    "name": "DSUCTION",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Diameter at the inlet of the suction branch"
   },
   {
    "name": "DTHROAT",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Diameter of the throat"
   },
   {
    "name": "DTPLOT",
    "type": "Real",
    "default": "0",
    "required": false,
    "unit": "s",
    "desc": "Interval for update of server data."
   },
   {
    "name": "DTPLOT",
    "type": "Real",
    "default": "0",
    "required": false,
    "unit": "s",
    "desc": "Interval for update of server data."
   },
   {
    "name": "JETLOSS",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Jet loss coefficient. Range from 0 (no loss) to 1."
   },
   {
    "name": "KDIFFUSER",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Loss coefficient for diffuser. Range from 0 (no loss) to 1."
   },
   {
    "name": "KNOZZLE",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Loss coefficient for nozzle. Range from 0 (no loss) to 100."
   },
   {
    "name": "KSUCTION",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Loss coefficient for suction line. Range from 0 (no loss) to 100."
   },
   {
    "name": "KTHROAT",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Loss coefficient for throat. Range from 0 (no loss) to 100."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "OUTPUT",
    "type": "SymbolList",
    "default": "<None>",
    "required": true,
    "unit": "NoUnit",
    "desc": "Choose visibility for output variable. <None>: Output is only used internally for signal connections. OPC: The output will be visible on the OPC server (if SERVEROPTIONS is specified). FILE: Output is written to the trend plot file."
   },
   {
    "name": "TRANSMITTER",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Transmitter for which the variable is to be plotted."
   },
   {
    "name": "TRANSMITTER",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Transmitter for which the variable is to be plotted."
   },
   {
    "name": "VARIABLE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "ValueUnitPair",
    "desc": "List of variables to be printed. Units may be specified."
   },
   {
    "name": "VARIABLE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "ValueUnitPair",
    "desc": "List of variables to be printed. Units may be specified."
   },
   {
    "name": "VARIABLE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "ValueUnitPair",
    "desc": "List of variables to be printed. Units may be specified."
   },
   {
    "name": "VARIABLE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "ValueUnitPair",
    "desc": "List of variables to be printed. Units may be specified."
   }
  ]
 },
 "JunctionNode": {
  "olgaBlock": "JunctionNode",
  "cfBlock": null,
  "count": 13,
  "keywords": [
   {
    "name": "DTPLOT",
    "type": "Real",
    "default": "0",
    "required": false,
    "unit": "s",
    "desc": "Interval for update of server data."
   },
   {
    "name": "DTPLOT",
    "type": "Real",
    "default": "0",
    "required": false,
    "unit": "s",
    "desc": "Interval for update of server data."
   },
   {
    "name": "EXPOSE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "NoUnit",
    "desc": "States which keys should be made available as input variables on the OPC server."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "MOMTRANSFERFACTOR",
    "type": "Real",
    "default": "0",
    "required": false,
    "unit": "-",
    "desc": "Scaling momentum transferred over a node"
   },
   {
    "name": "OUTPUT",
    "type": "SymbolList",
    "default": "<None>",
    "required": true,
    "unit": "NoUnit",
    "desc": "Choose visibility for output variable. <None>: Output is only used internally for signal connections. OPC: The output will be visible on the OPC server (if SERVEROPTIONS is specified). FILE: Output is written to the trend plot file."
   },
   {
    "name": "TRANSMITTER",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Transmitter for which the variable is to be plotted."
   },
   {
    "name": "TRANSMITTER",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Transmitter for which the variable is to be plotted."
   },
   {
    "name": "VARIABLE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "ValueUnitPair",
    "desc": "List of variables to be printed. Units may be specified."
   },
   {
    "name": "VARIABLE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "ValueUnitPair",
    "desc": "List of variables to be printed. Units may be specified."
   },
   {
    "name": "VARIABLE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "ValueUnitPair",
    "desc": "List of variables to be printed. Units may be specified."
   },
   {
    "name": "VARIABLE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "ValueUnitPair",
    "desc": "List of variables to be printed. Units may be specified."
   }
  ]
 },
 "Library": {
  "olgaBlock": "Library",
  "cfBlock": "fluid",
  "count": 245,
  "keywords": [
   {
    "name": "A",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "kg/s",
    "desc": "Coefficient A in the linear correlation for flow between the reservoir and the wellbore. Less than zero if a minimum pressure difference is required for flow. Mass fractions (given in the reservoir contact) is used to calculate the split between the phases."
   },
   {
    "name": "A",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "kg/s",
    "desc": "Coefficient A in the linear correlation for flow between the reservoir and the wellbore. Less than zero if a minimum pressure difference is required for flow. Mass fractions (given in the reservoir contact) is used to calculate the split between the phases."
   },
   {
    "name": "ADIM",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Drainage width perpendicular to the well."
   },
   {
    "name": "AGEBOUNDARIES",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "s",
    "desc": "Boundaries of age groups [s].  N AGEBOUNDARIES give N+1 age groups, one below the lowest boundary, one above the highest boundary, and N-1 groups bounded by the N boundaries."
   },
   {
    "name": "AGING",
    "type": "Symbol",
    "default": "OFF",
    "required": true,
    "unit": "NoUnit",
    "desc": "Switch for activating aging effect on."
   },
   {
    "name": "AMPLITUDE",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Amplitude of the sine function"
   },
   {
    "name": "B",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "kg/s-Pa",
    "desc": "Coefficient B in the linear correlation for flow between the reservoir and the wellbore. Mass fractions (given in the reservoir contact) is used to calculate the split between the phases."
   },
   {
    "name": "B",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "kg/s-Pa",
    "desc": "Coefficient B in the linear correlation for flow between the reservoir and the wellbore. Mass fractions (given in the reservoir contact) is used to calculate the split between the phases."
   },
   {
    "name": "B",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "kg/s-Pa",
    "desc": "Coefficient B in the linear correlation for flow between the reservoir and the wellbore. Mass fractions (given in the reservoir contact) is used to calculate the split between the phases."
   },
   {
    "name": "B",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "kg/s-Pa",
    "desc": "Coefficient B in the linear correlation for flow between the reservoir and the wellbore. Mass fractions (given in the reservoir contact) is used to calculate the split between the phases."
   },
   {
    "name": "BDIM",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Drainage length parallel to the well."
   },
   {
    "name": "BOOIL",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Oil formation volume factor."
   },
   {
    "name": "BOOIL",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Oil formation volume factor."
   },
   {
    "name": "BOOIL",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Oil formation volume factor."
   },
   {
    "name": "BOOIL",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Oil formation volume factor."
   },
   {
    "name": "BPPRESSURE",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "Pa",
    "desc": "Bubble point pressure at reservoir temperature for Undersaturated oil wells."
   },
   {
    "name": "C",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Well flow equation coefficient C. Unit: scf/d/psi2n (where n is given in EXPONENTN)."
   },
   {
    "name": "C",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Well flow equation coefficient C. Unit: scf/d/psi2n (where n is given in EXPONENTN)."
   },
   {
    "name": "C",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Well flow equation coefficient C. Unit: scf/d/psi2n (where n is given in EXPONENTN)."
   },
   {
    "name": "C",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Well flow equation coefficient C. Unit: scf/d/psi2n (where n is given in EXPONENTN)."
   },
   {
    "name": "CAPACITY",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "J/kg-C",
    "desc": "Heat capacity of ambient fluid. If HOUTEROPTION is AIR, 1005 J/KG-K is used. If HOUTEROPTION is WATER, 3978 J/KG-K is used. Input can either be a single value (constant along bundle length), two values (length-interpolated) or given explicitly for each section."
   },
   {
    "name": "CAPACITY",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "J/kg-C",
    "desc": "Heat capacity of ambient fluid. If HOUTEROPTION is AIR, 1005 J/KG-K is used. If HOUTEROPTION is WATER, 3978 J/KG-K is used. Input can either be a single value (constant along bundle length), two values (length-interpolated) or given explicitly for each section."
   },
   {
    "name": "CARRIERPHASE",
    "type": "Symbol",
    "default": "WATER",
    "required": true,
    "unit": "NoUnit",
    "desc": "Carrying phase of the inhibitor. KHI will not follow any vaporization to the gas phase. Gas/liquid phase transfer will not affect the KHI amounts in the carrying phase, only the concentrations."
   },
   {
    "name": "COLUMNHEADER",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "ValueUnitPair",
    "desc": "Units and orders of columns of the temperature and pressure in the HYDRATEFILE. By default the first column is for temperature and the second for pressures."
   },
   {
    "name": "COMBINETYPE",
    "type": "Symbol",
    "default": "ADDITIVE",
    "required": true,
    "unit": "NoUnit",
    "desc": "This key determines how the time series in SERIESREF are combined. When using SEQUENTIAL, the time series are combined in sequence according to the order in which they are defined. The transition from one to the next is defined in the keys TRANSITIONTIME and TRANSITION. If ADDITIVE is used, the valu"
   },
   {
    "name": "CONDMULT",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Conductivity multiplier below PHCHMIN. Between PHCMIN and PHCMAX, the multiplier is linearly interpolated from CONDMULT to 1."
   },
   {
    "name": "CONDUCTIVITY",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "W/m-C",
    "desc": "Thermal conductivity of ambient fluid. If HOUTEROPTION is AIR, 0.0251 W/mK is used. If HOUTEROPTION is WATER, 0.587 W/mK is used. Input can either be a single value (constant along bundle length), two values (length-interpolated) or given explicitly for each section."
   },
   {
    "name": "CONTROLLERLABEL",
    "type": "Symbol",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Name of controller for electric heating"
   },
   {
    "name": "DELTAP",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "Pa",
    "desc": "Pump differential pressure. Linear interpolation is used for list of values."
   },
   {
    "name": "DENSITY",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "kg/m3",
    "desc": "Density of ambient fluid. If HOUTEROPTION is AIR, 1.217 kg/m3 is used. If HOUTEROPTION is WATER, 1028.4 kg/m3 is used. Input can either be a single value (constant along bundle length), two values (length-interpolated) or given explicitly for each section."
   },
   {
    "name": "DENSITY",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "kg/m3",
    "desc": "Density of ambient fluid. If HOUTEROPTION is AIR, 1.217 kg/m3 is used. If HOUTEROPTION is WATER, 1028.4 kg/m3 is used. Input can either be a single value (constant along bundle length), two values (length-interpolated) or given explicitly for each section."
   },
   {
    "name": "DENSITY",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "kg/m3",
    "desc": "Density of ambient fluid. If HOUTEROPTION is AIR, 1.217 kg/m3 is used. If HOUTEROPTION is WATER, 1028.4 kg/m3 is used. Input can either be a single value (constant along bundle length), two values (length-interpolated) or given explicitly for each section."
   },
   {
    "name": "DIAMETER",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Hydraulic diameter of the pipe. Equivalent to the pipe's inner diameter for normal pipe flow."
   },
   {
    "name": "DISCRETIZATION",
    "type": "SymbolList",
    "default": "OFF",
    "required": false,
    "unit": "NoUnit",
    "desc": "Switch on or off auto-discretization for each wall material layer."
   },
   {
    "name": "ECCENT",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Wellbore eccentricity (vertical distance from the reservoir mid-height)."
   },
   {
    "name": "EFFICIENCY",
    "type": "RealList",
    "default": "0.1",
    "required": false,
    "unit": "-",
    "desc": "The fraction of the drill string power required to cut rock."
   },
   {
    "name": "ELASTIC",
    "type": "Symbol",
    "default": "OFF",
    "required": false,
    "unit": "NoUnit",
    "desc": "Calculate the effect of contraction/expansion of wall in pressure equation"
   },
   {
    "name": "ELECTRICHEAT",
    "type": "Symbol",
    "default": "OFF",
    "required": false,
    "unit": "NoUnit",
    "desc": "Switch electric heating on or off."
   },
   {
    "name": "EMOD",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "Pa",
    "desc": "Young's modulus of elasticity. Used to compute the radial flexibility of the pipe (typical value for steel: 2.1e11 Pa)."
   },
   {
    "name": "ERATIOMIN",
    "type": "Real",
    "default": "0.1",
    "required": false,
    "unit": "-",
    "desc": "Cut off ratio for material elasticity in adjacent wall layers. If the Young's modulus of the material in a wall layer is less than ERATIOMIN times the Young's modulus of the material in the inside wall layer, this and all subsequent layers will be ignored in the calculation of the total wall elastic"
   },
   {
    "name": "EXPANSION",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "1/C",
    "desc": "Thermal expansion coefficient of ambient fluid. If HOUTEROPTION is AIR, 3.47E-3 1/K is used. If HOUTEROPTION is WATER, 1.72E-4 1/K is used. Input can either be a single value (constant along bundle length), two values (length-interpolated) or given explicitly for each section."
   },
   {
    "name": "EXPONENTN",
    "type": "RealList",
    "default": "1.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Constant in Backpressure inflow equation. It normally varies between 0.5 and 1.0."
   },
   {
    "name": "EXPONENTN",
    "type": "RealList",
    "default": "1.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Constant in Backpressure inflow equation. It normally varies between 0.5 and 1.0."
   },
   {
    "name": "FACTOR",
    "type": "RealList",
    "default": "1",
    "required": false,
    "unit": "NoUnit",
    "desc": "Scaling factor for each time series in SERIESREF. If this key is not given, a factor of 1 is used."
   },
   {
    "name": "FANNTABLE",
    "type": "Symbol",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Label of Fann table in Fann file."
   },
   {
    "name": "FLUIDCOMPOSITION",
    "type": "Symbol",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Label of the Feed that defines the drilling fluid composition. Requires COMPOSITIONAL=ON under the OPTIONS keyword."
   },
   {
    "name": "FLUIDTABLE",
    "type": "Symbol",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Label or number of fluid table in PVT file."
   },
   {
    "name": "FROMFILE",
    "type": "Symbol",
    "default": "NO",
    "required": false,
    "unit": "NoUnit",
    "desc": "YES: The hydrate dissociation curve is to be read from a data file. NO: The hydrate curve is specified using the keys PRESSURE and TEMPERATURE."
   },
   {
    "name": "FUSIONMULT",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Heat capacity multiplier between PHCHMIN and PHCHMAX used to model latent heat of fusion. If FUSIONMULT is 0, the heat capacity multiplier is linearly interpolated from HCAPMULT to 1 between PHCMIN and PHCMAX."
   },
   {
    "name": "GASDIS",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "m",
    "desc": "Distance gas front has to travel before it reaches the well bore."
   },
   {
    "name": "GASPLIMIT",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "Pa",
    "desc": "Pressure at which the gas front will be at the well bore at steady-state conditions."
   },
   {
    "name": "GASRATIO",
    "type": "Real",
    "default": "",
    "required": true,
    "unit": "NoUnit",
    "desc": "The gas volume in the drilling fluid at standard conditions. The unit of GASRATIO, OILRATIO, WATERRATIO and WEIGHTMATERIALRATIO must be the same, but any volumetric unit  in addition to percent and fraction can be used."
   },
   {
    "name": "GFRTC",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "s",
    "desc": "Time constant for the gas front movement."
   },
   {
    "name": "GVF",
    "type": "Real",
    "default": "0",
    "required": false,
    "unit": "-",
    "desc": "Inlet gas volumetric fraction."
   },
   {
    "name": "HCAPMULT",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Heat capacity multiplier below PHCHMIN"
   },
   {
    "name": "HEAD",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Pump head. Linear interpolation is used for list of values."
   },
   {
    "name": "HEATCAPACITY",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "J/kg-C",
    "desc": "Heat capacity of hydrate particles."
   },
   {
    "name": "HIGHLOWBOUND",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "-",
    "desc": "Age output variables are set to zero if (tracer mass)/(tracer mass + carrier phase mass) of the requested feed/age group is lower than this value and the ratio hasn't been above HIGHLOWBOUND since it was lower than LOWLOWBOUND."
   },
   {
    "name": "HOLES",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Hole size (diameter). Normally given in inches (in)."
   },
   {
    "name": "HOLES",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Hole size (diameter). Normally given in inches (in)."
   },
   {
    "name": "HOLES",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Hole size (diameter). Normally given in inches (in)."
   },
   {
    "name": "HOLES",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Hole size (diameter). Normally given in inches (in)."
   },
   {
    "name": "HOLES",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Hole size (diameter). Normally given in inches (in)."
   },
   {
    "name": "HP",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Perforation interval"
   },
   {
    "name": "HPAY",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Net pay from inflow zone."
   },
   {
    "name": "HPAY",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Net pay from inflow zone."
   },
   {
    "name": "HPAY",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Net pay from inflow zone."
   },
   {
    "name": "HPAY",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Net pay from inflow zone."
   },
   {
    "name": "HPAY",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Net pay from inflow zone."
   },
   {
    "name": "HYDRATEFILE",
    "type": "String",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "The name of the file containing hydrate temperature as a function of pressure or vice versa. Must be specified when FROMFILE=YES."
   },
   {
    "name": "INHIBCONC",
    "type": "Real",
    "default": "0",
    "required": false,
    "unit": "-",
    "desc": "Inhibitor concentration (in weight percent) for a hydrate curve (default = 0)."
   },
   {
    "name": "INHIBITOR",
    "type": "Symbol",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "The inhibitor component to use with the hydrate curve. For Compositional Tracking only. The inhibitor component must be defined in the feed file, possible selections are: EtOH, MeOH, MEG, DEG and TEG."
   },
   {
    "name": "INJECTIONPRESSURE",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "Pa",
    "desc": "Injection pressure at which the GLV curve is defined."
   },
   {
    "name": "INNERDIAMETER",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Pipe's inner diameter."
   },
   {
    "name": "INNEREMISSIVITY",
    "type": "Real",
    "default": "0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Emissivity of inner surface of fluid layer."
   },
   {
    "name": "INTERPOLATION",
    "type": "Symbol",
    "default": "SECTIONWISE",
    "required": true,
    "unit": "NoUnit",
    "desc": "Type of interpolation used to calculate the ambient temperature and outer heat transfer coefficient. Note that the INTERPOLATION key is not used in TAMBIENTTABLE and HAMBIENTTABLE, as the interpolation is given by the type of table. Also outer heat transfer coefficient is only affected by the INTERP"
   },
   {
    "name": "KA",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "mD",
    "desc": "Permeability of damaged/compacted zone around perforation in the rock."
   },
   {
    "name": "KAPPA",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "1/Pa",
    "desc": "Radial flexibility of pipe (increase in area for a unit change in pressure relative to area of pipe). This key can be used to override the value calculated by OLGA. If this key is not given, OLGA will calculate the flexibility based on the pipe wall geometry and Young's modulus of elasticity (EMOD) "
   },
   {
    "name": "KHPAR",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "mD",
    "desc": "Permeability in the horizontal plane, parallel to the well."
   },
   {
    "name": "KHPAR",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "mD",
    "desc": "Permeability in the horizontal plane, parallel to the well."
   },
   {
    "name": "KHPER",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "mD",
    "desc": "Permeability in the horizontal plane, perpendicular to the well."
   },
   {
    "name": "KHPER",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "mD",
    "desc": "Permeability in the horizontal plane, perpendicular to the well."
   },
   {
    "name": "KPERM",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "mD",
    "desc": "Effective permeability."
   },
   {
    "name": "KPERM",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "mD",
    "desc": "Effective permeability."
   },
   {
    "name": "KPERM",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "mD",
    "desc": "Effective permeability."
   },
   {
    "name": "KPERM",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "mD",
    "desc": "Effective permeability."
   },
   {
    "name": "KPERM",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "mD",
    "desc": "Effective permeability."
   },
   {
    "name": "KV",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "mD",
    "desc": "Permeability in the vertical direction."
   },
   {
    "name": "KV",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "mD",
    "desc": "Permeability in the vertical direction."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "LOOKUP",
    "type": "Symbol",
    "default": "OFF",
    "required": true,
    "unit": "NoUnit",
    "desc": "Turn on look-up function."
   },
   {
    "name": "LOWLOWBOUND",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "-",
    "desc": "Age output variables are set to zero if (tracer mass)/(tracer mass + carrier phase mass) of the requested feed/age group is lower than this value."
   },
   {
    "name": "MATERIAL",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Names of the materials that constitutes the wall layers."
   },
   {
    "name": "MATERIAL",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Names of the materials that constitutes the wall layers."
   },
   {
    "name": "MAXDENSITY",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "kg/m3",
    "desc": "The maximum density of the drilling fluid to be used in the entire drilling process. The densisty must be given at standard conditions."
   },
   {
    "name": "MAXNOLAYERS",
    "type": "IntegerList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Maximum number of sub-layers allowed for each of the layers."
   },
   {
    "name": "MAXRATIO",
    "type": "RealList",
    "default": "2",
    "required": false,
    "unit": "-",
    "desc": "Maximum ratio of outer to inner radius of sub-layers."
   },
   {
    "name": "MAXVISCOSITY",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "N-s/m2",
    "desc": "The maximum viscosity of the drilling fluid to be used in the entire drilling process. The viscosity must be given at standard conditions."
   },
   {
    "name": "MINDENSITY",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "kg/m3",
    "desc": "The minimum density of the drilling fluid to be used in the entire drilling process. The density must be given at standard conditions."
   },
   {
    "name": "MINVISCOSITY",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "N-s/m2",
    "desc": "The minimum viscosity of the drilling fluid to be used in the entire drilling process. The viscosity must be given at standard conditions."
   },
   {
    "name": "MODELOPTION",
    "type": "Symbol",
    "default": "VOLUME",
    "required": false,
    "unit": "NoUnit",
    "desc": "Model option, either MASS, RESERVOIR or VOLUME."
   },
   {
    "name": "MODELOPTION",
    "type": "Symbol",
    "default": "VOLUME",
    "required": false,
    "unit": "NoUnit",
    "desc": "Model option, either MASS, RESERVOIR or VOLUME."
   },
   {
    "name": "MODELOPTION",
    "type": "Symbol",
    "default": "VOLUME",
    "required": false,
    "unit": "NoUnit",
    "desc": "Model option, either MASS, RESERVOIR or VOLUME."
   },
   {
    "name": "MODELOPTION",
    "type": "Symbol",
    "default": "VOLUME",
    "required": false,
    "unit": "NoUnit",
    "desc": "Model option, either MASS, RESERVOIR or VOLUME."
   },
   {
    "name": "MODELOPTION",
    "type": "Symbol",
    "default": "VOLUME",
    "required": false,
    "unit": "NoUnit",
    "desc": "Model option, either MASS, RESERVOIR or VOLUME."
   },
   {
    "name": "OFRTC",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "s",
    "desc": "Time constant for the oil front movement."
   },
   {
    "name": "OILDIS",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Distance oil front has to travel before it reaches the well bore."
   },
   {
    "name": "OILPLIMIT",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "Pa",
    "desc": "Pressure at which the oil front will be at the well bore at steady-state conditions."
   },
   {
    "name": "OILRATIO",
    "type": "Real",
    "default": "",
    "required": true,
    "unit": "NoUnit",
    "desc": "The oil volume in the drilling fluid at standard conditions. The unit of GASRATIO, OILRATIO, WATERRATIO and WEIGHTMATERIALRATIO must be the same, but any volumetric unit  in addition to percent and fraction can be used."
   },
   {
    "name": "OPENING",
    "type": "RealList",
    "default": "1.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Relative openings in the valve opening timetable."
   },
   {
    "name": "OUTEREMISSIVITY",
    "type": "Real",
    "default": "0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Emissivity of outer surface of fluid layer."
   },
   {
    "name": "PARTDENSITY",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "kg/m3",
    "desc": "Density of the particles."
   },
   {
    "name": "PARTDIAMETER",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "mm",
    "desc": "Diameter of the particles."
   },
   {
    "name": "PERIOD",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "s",
    "desc": "The time it takes for the sine function to start repeating itself."
   },
   {
    "name": "PERIODIC",
    "type": "Symbol",
    "default": "OFF",
    "required": false,
    "unit": "NoUnit",
    "desc": "If this key is set to ON, the function will be repeated. If the first and last value of the function are equal, the function will be smooth. If PERIODIC = OFF, the last value will be used for the remainder of the simulation when the time exceeds the defined range."
   },
   {
    "name": "PHASE",
    "type": "Symbol",
    "default": "THREE",
    "required": true,
    "unit": "NoUnit",
    "desc": "Define the number of phases to be simulated. In OLGA 6 the only option is THREE."
   },
   {
    "name": "PHASE",
    "type": "Symbol",
    "default": "THREE",
    "required": true,
    "unit": "NoUnit",
    "desc": "Define the number of phases to be simulated. In OLGA 6 the only option is THREE."
   },
   {
    "name": "PHCHMAX",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "C",
    "desc": "Upper temperature limit for phase change region"
   },
   {
    "name": "PHCHMIN",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "C",
    "desc": "Lower temperature limit for phase change region"
   },
   {
    "name": "PI",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "Sm3/s/Pa",
    "desc": "Productivity/injectivity index for the linear IPR. Given at standard conditions. The GOR from the PVT table or the specified GORST (in the reservoir contact) and the PHASE is used to calculate the split between the phases."
   },
   {
    "name": "PI",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "Sm3/s/Pa",
    "desc": "Productivity/injectivity index for the linear IPR. Given at standard conditions. The GOR from the PVT table or the specified GORST (in the reservoir contact) and the PHASE is used to calculate the split between the phases."
   },
   {
    "name": "POINT",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Define the list of values of both independent and dependent variables in the table (x1, y1, x2, y2, ...)."
   },
   {
    "name": "POWER",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "W/m",
    "desc": "Power per unit length for the electric heating time series."
   },
   {
    "name": "POWER",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "W/m",
    "desc": "Power per unit length for the electric heating time series."
   },
   {
    "name": "POWERCONTROL",
    "type": "Symbol",
    "default": "OFF",
    "required": false,
    "unit": "NoUnit",
    "desc": "Switch power control on or off."
   },
   {
    "name": "POWERMAX",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "W/m",
    "desc": "Max. power per unit length for electric heating if it is restricted by a control system."
   },
   {
    "name": "PREDEFPHASES",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "List of predefined phases"
   },
   {
    "name": "PRESSURE",
    "type": "Symbol",
    "default": "OFF",
    "required": true,
    "unit": "NoUnit",
    "desc": "Time-step control based on the second-order derivative of pressure w.r.t. time."
   },
   {
    "name": "QMAX",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "Sm3/s",
    "desc": "Maximum flow in Normalized Backpressure flow equation."
   },
   {
    "name": "QMAX",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "Sm3/s",
    "desc": "Maximum flow in Normalized Backpressure flow equation."
   },
   {
    "name": "RADIATION",
    "type": "RealList",
    "default": "0",
    "required": false,
    "unit": "W/m2",
    "desc": "Heat flux into solid due to external radiation."
   },
   {
    "name": "RADIUS",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Radius of the circle."
   },
   {
    "name": "RESERVOIRTYPE",
    "type": "Symbol",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "The type of reservoir, either OIL or GAS."
   },
   {
    "name": "RESERVOIRTYPE",
    "type": "Symbol",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "The type of reservoir, either OIL or GAS."
   },
   {
    "name": "RESEXT",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Reservoir extension."
   },
   {
    "name": "RESEXT",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Reservoir extension."
   },
   {
    "name": "RESEXT",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Reservoir extension."
   },
   {
    "name": "RESEXT",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Reservoir extension."
   },
   {
    "name": "RESEXT",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Reservoir extension."
   },
   {
    "name": "RESOFFSETX",
    "type": "Real",
    "default": "0.5",
    "required": false,
    "unit": "-",
    "desc": "Location of reservoir contact BOTTOMPOSITION relative to reservoir extension in the coordinate system of the reservoir model.  The x-direction is the  direction perpendicular to the wellbore in the horizontal plane."
   },
   {
    "name": "RESOFFSETY",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "-",
    "desc": "Location of reservoir contact BOTTOMPOSITION relative to reservoir extension in the coordinate system of the reservoir model.  The y-direction is the  direction parallell to the wellbore in the horizontal plane."
   },
   {
    "name": "RESOFFSETZ",
    "type": "Real",
    "default": "0.5",
    "required": false,
    "unit": "-",
    "desc": "Location of reservoir contact BOTTOMPOSITION relative to reservoir extension in the coordinate system of the reservoir model.  The z-direction is the direction opposite of gravity."
   },
   {
    "name": "REXT",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Effective boundary radius of drainage area."
   },
   {
    "name": "REXT",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Effective boundary radius of drainage area."
   },
   {
    "name": "RHEOLOGYMODEL",
    "type": "Symbol",
    "default": "",
    "required": true,
    "unit": "NoUnit",
    "desc": "Type of rheology model to use for this drilling fluid if RHEOLOGYTABLE or FANNTABLE is given."
   },
   {
    "name": "RHEOLOGYTABLE",
    "type": "Symbol",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Label of rheology table in rheology file."
   },
   {
    "name": "RWELL",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Sandface radius (such as pipe + annulus + cement)."
   },
   {
    "name": "RWELL",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Sandface radius (such as pipe + annulus + cement)."
   },
   {
    "name": "SERIES",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Series of function values at corresponding times defined in key TIME"
   },
   {
    "name": "SERIESREF",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "List of TIMESERIES labels to be used. Note that circular references are not allowed."
   },
   {
    "name": "SKIND",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "1/Sm3/s",
    "desc": "Turbulent non-darcy skin. Normally given in (1/MMSCF/d)."
   },
   {
    "name": "SKIND",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "1/Sm3/s",
    "desc": "Turbulent non-darcy skin. Normally given in (1/MMSCF/d)."
   },
   {
    "name": "SKIND",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "1/Sm3/s",
    "desc": "Turbulent non-darcy skin. Normally given in (1/MMSCF/d)."
   },
   {
    "name": "SKINS",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Mechanical skin factor."
   },
   {
    "name": "SKINS",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Mechanical skin factor."
   },
   {
    "name": "SKINS",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Mechanical skin factor."
   },
   {
    "name": "SKINS",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Mechanical skin factor."
   },
   {
    "name": "SKINS",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Mechanical skin factor."
   },
   {
    "name": "SKINS",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Mechanical skin factor."
   },
   {
    "name": "SKINS",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Mechanical skin factor."
   },
   {
    "name": "SPEED",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "rpm",
    "desc": "Pump speed.  Linear interpolation is used for list of values."
   },
   {
    "name": "STDMUDWEIGHT",
    "type": "Real",
    "default": "",
    "required": true,
    "unit": "kg/m3",
    "desc": "Mud weight at standard conditions."
   },
   {
    "name": "TABLE",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Label of table for valve characteristics."
   },
   {
    "name": "TABLE",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Label of table for valve characteristics."
   },
   {
    "name": "TEMPERATURE",
    "type": "Symbol",
    "default": "WALL",
    "required": true,
    "unit": "NoUnit",
    "desc": "Specify the desired temperature calculation option. OFF: No temperature calculation, initial values are used. ADIABATIC: No energy exchange with the walls. Adiabatic flow is assumed. UGIVEN: Total heat transfer coefficient for the pipe-wall is given. No wall temperatures are calculated. WALL: Heat t"
   },
   {
    "name": "TEMPERATURE",
    "type": "Symbol",
    "default": "WALL",
    "required": true,
    "unit": "NoUnit",
    "desc": "Specify the desired temperature calculation option. OFF: No temperature calculation, initial values are used. ADIABATIC: No energy exchange with the walls. Adiabatic flow is assumed. UGIVEN: Total heat transfer coefficient for the pipe-wall is given. No wall temperatures are calculated. WALL: Heat t"
   },
   {
    "name": "THICK",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Reservoir thickness."
   },
   {
    "name": "THICK",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Reservoir thickness."
   },
   {
    "name": "THICKNESS",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Thickness of each wall layer."
   },
   {
    "name": "TIME",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "s",
    "desc": "Time series for the SETPOINT key."
   },
   {
    "name": "TIME",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "s",
    "desc": "Time series for the SETPOINT key."
   },
   {
    "name": "TIME",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "s",
    "desc": "Time series for the SETPOINT key."
   },
   {
    "name": "TIME",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "s",
    "desc": "Time series for the SETPOINT key."
   },
   {
    "name": "TIME",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "s",
    "desc": "Time series for the SETPOINT key."
   },
   {
    "name": "TIME",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "s",
    "desc": "Time series for the SETPOINT key."
   },
   {
    "name": "TIME",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "s",
    "desc": "Time series for the SETPOINT key."
   },
   {
    "name": "TIME",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "s",
    "desc": "Time series for the SETPOINT key."
   },
   {
    "name": "TIME",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "s",
    "desc": "Time series for the SETPOINT key."
   },
   {
    "name": "TIME",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "s",
    "desc": "Time series for the SETPOINT key."
   },
   {
    "name": "TIME",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "s",
    "desc": "Time series for the SETPOINT key."
   },
   {
    "name": "TIME",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "s",
    "desc": "Time series for the SETPOINT key."
   },
   {
    "name": "TIME0",
    "type": "Real",
    "default": "0",
    "required": false,
    "unit": "s",
    "desc": "This key is used to define the phase shift of the sine function. If it is set to a quarter period, a cosine function is created."
   },
   {
    "name": "TORQUE",
    "type": "RealList",
    "default": "0.0",
    "required": false,
    "unit": "Nm",
    "desc": "Drill string torque"
   },
   {
    "name": "TRANSITION",
    "type": "Symbol",
    "default": "LINEAR",
    "required": true,
    "unit": "NoUnit",
    "desc": "Type of transition from one time series in SERIESREF to the next."
   },
   {
    "name": "TRANSITIONTIME",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "s",
    "desc": "This key is used to determine the points in time when the transition from one time series in SERIESREF to the next occur. If PERIODIC = ON, the difference between the first and last point is used to determine the period of the function."
   },
   {
    "name": "TYPE",
    "type": "Symbol",
    "default": "VERTICALPOINTS",
    "required": true,
    "unit": "NoUnit",
    "desc": "Type of ambient data input. If TYPE = VERTICALPOINTS, ambient heat transfer coefficient, ambient temperature, radiation and emissivity will be linearly interpolated in the vertical axis between AMBIENTDATA definitions. For TYPE = SIMPLEBURIED, only a single AMBIENTDATA can be defined but different a"
   },
   {
    "name": "TYPE",
    "type": "Symbol",
    "default": "VERTICALPOINTS",
    "required": true,
    "unit": "NoUnit",
    "desc": "Type of ambient data input. If TYPE = VERTICALPOINTS, ambient heat transfer coefficient, ambient temperature, radiation and emissivity will be linearly interpolated in the vertical axis between AMBIENTDATA definitions. For TYPE = SIMPLEBURIED, only a single AMBIENTDATA can be defined but different a"
   },
   {
    "name": "TYPE",
    "type": "Symbol",
    "default": "VERTICALPOINTS",
    "required": true,
    "unit": "NoUnit",
    "desc": "Type of ambient data input. If TYPE = VERTICALPOINTS, ambient heat transfer coefficient, ambient temperature, radiation and emissivity will be linearly interpolated in the vertical axis between AMBIENTDATA definitions. For TYPE = SIMPLEBURIED, only a single AMBIENTDATA can be defined but different a"
   },
   {
    "name": "TYPE",
    "type": "Symbol",
    "default": "VERTICALPOINTS",
    "required": true,
    "unit": "NoUnit",
    "desc": "Type of ambient data input. If TYPE = VERTICALPOINTS, ambient heat transfer coefficient, ambient temperature, radiation and emissivity will be linearly interpolated in the vertical axis between AMBIENTDATA definitions. For TYPE = SIMPLEBURIED, only a single AMBIENTDATA can be defined but different a"
   },
   {
    "name": "TYPE",
    "type": "Symbol",
    "default": "VERTICALPOINTS",
    "required": true,
    "unit": "NoUnit",
    "desc": "Type of ambient data input. If TYPE = VERTICALPOINTS, ambient heat transfer coefficient, ambient temperature, radiation and emissivity will be linearly interpolated in the vertical axis between AMBIENTDATA definitions. For TYPE = SIMPLEBURIED, only a single AMBIENTDATA can be defined but different a"
   },
   {
    "name": "UDPHASES",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "List of User Defined (UD) phases"
   },
   {
    "name": "VISCOSITY",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "N-s/m2",
    "desc": "Viscosity of ambient fluid. If HOUTEROPTION is AIR, 1.78E-5 N-s/m2 is used. If HOUTEROPTION is WATER, 1.40E-3 N-s/m2 is used. Input can either be a single value (constant along bundle length), two values (length-interpolated) or given explicitly for each section."
   },
   {
    "name": "VISCOSITYBCONST",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "B constant in the Vogel viscosity model for oil and water based muds. visc = visc0*exp(B/(T+C)) where visc0 is given in SOURCE and/or NODE."
   },
   {
    "name": "VISCOSITYCCONST",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "C constant in the Vogel viscosity model for oil and water based muds. visc = visc0*exp(B/(T+C)) where visc0 is given in SOURCE and/or NODE."
   },
   {
    "name": "VISGRES",
    "type": "Real",
    "default": "-1",
    "required": false,
    "unit": "N-s/m2",
    "desc": "Viscosity of gas reservoir conditions. By default value from PVT table is used."
   },
   {
    "name": "VISGRES",
    "type": "Real",
    "default": "-1",
    "required": false,
    "unit": "N-s/m2",
    "desc": "Viscosity of gas reservoir conditions. By default value from PVT table is used."
   },
   {
    "name": "VISGRES",
    "type": "Real",
    "default": "-1",
    "required": false,
    "unit": "N-s/m2",
    "desc": "Viscosity of gas reservoir conditions. By default value from PVT table is used."
   },
   {
    "name": "VISLRES",
    "type": "Real",
    "default": "-1",
    "required": false,
    "unit": "N-s/m2",
    "desc": "Viscosity of oil reservoir conditions. By default value from PVT table is used."
   },
   {
    "name": "VISLRES",
    "type": "Real",
    "default": "-1",
    "required": false,
    "unit": "N-s/m2",
    "desc": "Viscosity of oil reservoir conditions. By default value from PVT table is used."
   },
   {
    "name": "VISRES",
    "type": "Real",
    "default": "-1",
    "required": false,
    "unit": "N-s/m2",
    "desc": "Viscosity at reservoir conditions. By default (negative value given) the viscosity from the PVT table is used."
   },
   {
    "name": "VISRES",
    "type": "Real",
    "default": "-1",
    "required": false,
    "unit": "N-s/m2",
    "desc": "Viscosity at reservoir conditions. By default (negative value given) the viscosity from the PVT table is used."
   },
   {
    "name": "VOLUMEFLOW",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "m3/h",
    "desc": "Volumetric flow rate through pump. Linear interpolation is used for list of values."
   },
   {
    "name": "WALLAYER",
    "type": "Integer",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Wall layer for electric heating."
   },
   {
    "name": "WATDIS",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Distance water front has to travel before it reaches the well bore. This key can only be used if water option is available. Non-zero values are ignored for two-phase simulations, even if the water option is available."
   },
   {
    "name": "WATERRATIO",
    "type": "Real",
    "default": "",
    "required": true,
    "unit": "NoUnit",
    "desc": "The water volume in the drilling fluid at standard conditions. The unit of GASRATIO, OILRATIO, WATERRATIO and WEIGHTMATERIALRATIO must be the same, but any volumetric unit  in addition to percent and fraction can be used."
   },
   {
    "name": "WATPLIMIT",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "Pa",
    "desc": "Pressure at which the water front will be at the well bore at steady-state conditions. This key can only be used if water option is available."
   },
   {
    "name": "WEIGHTMATERIAL",
    "type": "Symbol",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Name of the weight material in the drilling fluid."
   },
   {
    "name": "WEIGHTMATERIALRATIO",
    "type": "Real",
    "default": "",
    "required": true,
    "unit": "NoUnit",
    "desc": "The weight material volume in the drilling fluid at standard conditions. The unit of GASRATIO, OILRATIO, WATERRATIO and WEIGHTMATERIALRATIO must be the same, but any volumetric unit  in addition to percent and fraction can be used."
   },
   {
    "name": "WFRTC",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "s",
    "desc": "Time constant for the water front movement. This key can only be used if water option is available."
   },
   {
    "name": "XLOOKUPVARIABLE",
    "type": "Symbol",
    "default": "YVAR",
    "required": true,
    "unit": "NoUnit",
    "desc": "Name of x variable"
   },
   {
    "name": "XPOINTS",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "x-coordinates of the polygon points. Polygon points have to be specified counter clockwise."
   },
   {
    "name": "XVARIABLE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "ValueUnitPair",
    "desc": "Independent variable name. Enter a unit (recommended)."
   },
   {
    "name": "X_LOWER_LEFT",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "x-coordinate of the lower left corner of the rectangle."
   },
   {
    "name": "X_UPPER_RIGHT",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "x-coordinate of the upper right corner of the rectangle."
   },
   {
    "name": "YPOINTS",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "y-coordinates of the polygon points. Polygon points have to be specified counter clockwise."
   },
   {
    "name": "YVARIABLE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "ValueUnitPair",
    "desc": "Dependent variable name. Enter a unit (recommended)."
   },
   {
    "name": "Y_LOWER_LEFT",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "y-coordinate of the lower left corner of the rectangle."
   },
   {
    "name": "Y_UPPER_RIGHT",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "y-coordinate of the upper right  corner of the rectangle."
   },
   {
    "name": "ZFACT",
    "type": "Real",
    "default": "1",
    "required": false,
    "unit": "NoUnit",
    "desc": "Reservoir gas compressibility factor."
   },
   {
    "name": "ZFACT",
    "type": "Real",
    "default": "1",
    "required": false,
    "unit": "NoUnit",
    "desc": "Reservoir gas compressibility factor."
   },
   {
    "name": "ZFACT",
    "type": "Real",
    "default": "1",
    "required": false,
    "unit": "NoUnit",
    "desc": "Reservoir gas compressibility factor."
   },
   {
    "name": "ZFACT",
    "type": "Real",
    "default": "1",
    "required": false,
    "unit": "NoUnit",
    "desc": "Reservoir gas compressibility factor."
   },
   {
    "name": "ZFACT",
    "type": "Real",
    "default": "1",
    "required": false,
    "unit": "NoUnit",
    "desc": "Reservoir gas compressibility factor."
   }
  ]
 },
 "ManualController": {
  "olgaBlock": "ManualController",
  "cfBlock": null,
  "count": 20,
  "keywords": [
   {
    "name": "CLOSINGTIME",
    "type": "Real",
    "default": "10.0",
    "required": false,
    "unit": "s",
    "desc": "Time required to change valve settings or compressor speed from maximum to minimum value."
   },
   {
    "name": "DTPLOT",
    "type": "Real",
    "default": "0",
    "required": false,
    "unit": "s",
    "desc": "Interval for update of server data."
   },
   {
    "name": "EXPOSE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "NoUnit",
    "desc": "States which keys should be made available as input variables on the OPC server."
   },
   {
    "name": "HTEXT",
    "type": "Real",
    "default": "-1",
    "required": false,
    "unit": "s",
    "desc": "External time step limitation. If HTEXT is less than or equal to zero, external timestep limitation is disabled."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "MANUALOUTPUT",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Manual output."
   },
   {
    "name": "MAXCHANGE",
    "type": "Real",
    "default": "0.2",
    "required": false,
    "unit": "NoUnit",
    "desc": "Analog controller: Maximum allowed change in controller output signal from one time-step to the next. This restriction is used by the time-step control. If the change in output exceeds this value, OLGA will go back to the previous point in time and integrate with a shorter time-step. Digital control"
   },
   {
    "name": "MAXSIGNAL",
    "type": "Real",
    "default": "1.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Maximum output signal."
   },
   {
    "name": "MINSIGNAL",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Minimum output signal."
   },
   {
    "name": "MODE",
    "type": "SymbolList",
    "default": "EXTERNALSETPOINT",
    "required": true,
    "unit": "NoUnit",
    "desc": "AUTOMATIC: The setpoint is defined on the controller. MANUAL: The controller output is given by key MANUALOUTPUT. EXTERNALSIGNAL: The controller output is given by the controller connected to the SIGNAL terminal. EXTERNALSETPOINT the setpoint is given by the controller connected to the SETPOINT term"
   },
   {
    "name": "OPENINGTIME",
    "type": "Real",
    "default": "10.0",
    "required": false,
    "unit": "s",
    "desc": "Time required to change valve settings or compressor speed from minimum to maximum value."
   },
   {
    "name": "RANGECHECK",
    "type": "Symbol",
    "default": "OFF",
    "required": true,
    "unit": "NoUnit",
    "desc": "If RANGECHECK=ON MINSIGNAL and MAXSIGNAL will be used to limit the output signal."
   },
   {
    "name": "SAMPLETIME",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "s",
    "desc": "Time interval between each sampling of input. Activates digital controller option."
   },
   {
    "name": "SETPOINT",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Setpoint values."
   },
   {
    "name": "STROKETIME",
    "type": "Real",
    "default": "10.0",
    "required": false,
    "unit": "s",
    "desc": "Stroke or actuator time. Time required to change valve settings or compressor speed from minimum to maximum value and vice versa."
   },
   {
    "name": "TIME",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "s",
    "desc": "Time series for the SETPOINT key."
   },
   {
    "name": "TIMESTEPCONTROL",
    "type": "Symbol",
    "default": "ON",
    "required": true,
    "unit": "NoUnit",
    "desc": "If TIMESTEPCONTROL=OFF the time step control is bypassed. If STROKETIME is less than DTMIN the time step control is also bypassed."
   },
   {
    "name": "VARIABLE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "ValueUnitPair",
    "desc": "List of variables to be printed. Units may be specified."
   },
   {
    "name": "VARIABLE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "ValueUnitPair",
    "desc": "List of variables to be printed. Units may be specified."
   },
   {
    "name": "VARIABLE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "ValueUnitPair",
    "desc": "List of variables to be printed. Units may be specified."
   }
  ]
 },
 "Node": {
  "olgaBlock": "Node",
  "cfBlock": "nodes",
  "count": 77,
  "keywords": [
   {
    "name": "CGR",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "Sm3/Sm3",
    "desc": "Condensate-gas ratio. By default, CGR from the PVT table is used."
   },
   {
    "name": "DENSITY",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "kg/m3",
    "desc": "Density of ambient fluid. If HOUTEROPTION is AIR, 1.217 kg/m3 is used. If HOUTEROPTION is WATER, 1028.4 kg/m3 is used. Input can either be a single value (constant along bundle length), two values (length-interpolated) or given explicitly for each section."
   },
   {
    "name": "DPDGG",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "Pa-s/kg",
    "desc": "Pressure - gas mass flow differential"
   },
   {
    "name": "DPDGLTHL",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "Pa-s/kg",
    "desc": "Pressure - oil mass flow differential"
   },
   {
    "name": "DPDGLTWT",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "Pa-s/kg",
    "desc": "Pressure - water mass flow differential"
   },
   {
    "name": "DRILLINGFLUID",
    "type": "Symbol",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Refer to the drilling fluid defined by the keyword DRILLINGFLUID. Requires access to the Wells module."
   },
   {
    "name": "DTPLOT",
    "type": "Real",
    "default": "0",
    "required": false,
    "unit": "s",
    "desc": "Interval for update of server data."
   },
   {
    "name": "DTPLOT",
    "type": "Real",
    "default": "0",
    "required": false,
    "unit": "s",
    "desc": "Interval for update of server data."
   },
   {
    "name": "ENERGY",
    "type": "Symbol",
    "default": "OFF",
    "required": true,
    "unit": "NoUnit",
    "desc": "Time-step control based on change in energy from one time step to the next."
   },
   {
    "name": "ENERGYFACTOR",
    "type": "Real",
    "default": "0.05",
    "required": false,
    "unit": "NoUnit",
    "desc": "Tuning factor for energy change time-step criterion."
   },
   {
    "name": "EXPOSE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "NoUnit",
    "desc": "States which keys should be made available as input variables on the OPC server."
   },
   {
    "name": "FEEDMASSFLOW",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "kg/s",
    "desc": "Mass rate for each feed (used when mass source is defined). One item per time and feed."
   },
   {
    "name": "FEEDMASSFRACTION",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "-",
    "desc": "Mass fraction of each feed (used when pressure driven source is defined). One item per time and feed."
   },
   {
    "name": "FEEDMOLEFLOW",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "kmol/s",
    "desc": "Mole rate for each feed (used when mass source is defined). One item per time and feed."
   },
   {
    "name": "FEEDMOLEFRACTION",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "-",
    "desc": "Mole fraction of each feed (used when pressure driven source is defined). One item per time and feed."
   },
   {
    "name": "FEEDNAME",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Labels of feeds in the mass source defining the fluid composition. Requires COMPOSITIONAL=ON or BLACKOIL under the OPTIONS keyword."
   },
   {
    "name": "FEEDSTDFLOW",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "Sm3/s",
    "desc": "Volumetric flow rate at standard condition of phase PHASE for each feed specified by FEEDNAME (only for Blackoil model)."
   },
   {
    "name": "FEEDVOLFRACTION",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "-",
    "desc": "Volume fraction of each feed given in FEEDNAME for choke model (only for Blackoil model)."
   },
   {
    "name": "FLUID",
    "type": "Symbol",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Label or number of the fluid table to apply for this branch. If a keyword based pvt-file is used, FLUID has to be the LABEL given in the pvt-file, i.e., numbering is not valid for this format."
   },
   {
    "name": "FLUIDTYPE",
    "type": "Symbol",
    "default": "",
    "required": true,
    "unit": "NoUnit",
    "desc": "The phase of the fluid flowing in the single-phase line."
   },
   {
    "name": "GASCMASS",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "kg/m3",
    "desc": "Normalized gas masses for each component (volumefractions multiplied by density)"
   },
   {
    "name": "GASFRACEQ",
    "type": "RealList",
    "default": "1.0",
    "required": false,
    "unit": "-",
    "desc": "By default, the equilibrium gas fraction of the total flow is used for the gas flow in the compositional or the Black oil model (GASFRACEQ=1), however the user may specify a fraction of the gas equilibrium flow to be sent into the pipeline."
   },
   {
    "name": "GASFRACTION",
    "type": "RealList",
    "default": "-1.0",
    "required": false,
    "unit": "-",
    "desc": "Gas mass fraction in gas and oil mixture. By default, the gas mass fraction from the PVT table is used for inflow (GASFRACTION=-1). A list of both positive and negative values is not allowed. For outflow, the gas mass fraction can be specified as equal to the gas mass fraction in the source section "
   },
   {
    "name": "GLR",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "Sm3/Sm3",
    "desc": "Gas/liquid ratio. Alternative to GOR."
   },
   {
    "name": "GOR",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "Sm3/Sm3",
    "desc": "Gas/oil ratio. The GOR should not be larger than 1000 Sm3/Sm3."
   },
   {
    "name": "HTEXT",
    "type": "Real",
    "default": "-1",
    "required": false,
    "unit": "s",
    "desc": "External time step limitation. If HTEXT is less than or equal to zero, external timestep limitation is disabled."
   },
   {
    "name": "INFO",
    "type": "String",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "General information about the case."
   },
   {
    "name": "INHIBFRACTION",
    "type": "RealList",
    "default": "0.0",
    "required": false,
    "unit": "-",
    "desc": "Mass fraction of inhibitor in the water phase."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "LINE",
    "type": "Symbol",
    "default": "NO",
    "required": true,
    "unit": "NoUnit",
    "desc": "NO: Three-phase flow. YES: Use a single-phase fluid in the flowline."
   },
   {
    "name": "MASS",
    "type": "Symbol",
    "default": "OFF",
    "required": true,
    "unit": "NoUnit",
    "desc": "Time-step control based on change in mass from one time step to the next."
   },
   {
    "name": "MASSFACTOR",
    "type": "Real",
    "default": "0.05",
    "required": false,
    "unit": "NoUnit",
    "desc": "Tuning factor for mass change time-step criterion."
   },
   {
    "name": "MASSFLOW",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "kg/s",
    "desc": "Total mass flow rate for the time series."
   },
   {
    "name": "MAXPRESSUREBOOST",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "Pa",
    "desc": "Maximum pressure boost for a crossover node."
   },
   {
    "name": "MOLWEIGHT",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "kg/kmol",
    "desc": "Molecular weight of equivalent gas (total flow). By default, the gas density at standard conditions from the PVT table is used to determine the molecular weight."
   },
   {
    "name": "OILCMASS",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "kg/m3",
    "desc": "Normalized oil masses for each component (volumefractions multiplied by density)"
   },
   {
    "name": "OILFRACEQ",
    "type": "RealList",
    "default": "1.0",
    "required": false,
    "unit": "-",
    "desc": "By default, the equilibrium oil fraction of the total flow is used for the oil flow in the compositional or the Black oil model (OILFRACEQ=1), however the user may specify a fraction of the oil equilibrium flow to be sent into the pipeline."
   },
   {
    "name": "OUTPUT",
    "type": "SymbolList",
    "default": "<None>",
    "required": true,
    "unit": "NoUnit",
    "desc": "Choose visibility for output variable. <None>: Output is only used internally for signal connections. OPC: The output will be visible on the OPC server (if SERVEROPTIONS is specified). FILE: Output is written to the trend plot file."
   },
   {
    "name": "PARTICLEFRACTION",
    "type": "RealList",
    "default": "0.0",
    "required": false,
    "unit": "-",
    "desc": "Mass fraction of solid particles in total mixture. If a PARTICLES keyword is not specified in Library, default values for the density and diameter of the particles are used (see documentation of PARTICLES keyword)."
   },
   {
    "name": "PHASE",
    "type": "Symbol",
    "default": "THREE",
    "required": true,
    "unit": "NoUnit",
    "desc": "Define the number of phases to be simulated. In OLGA 6 the only option is THREE."
   },
   {
    "name": "PRESSURE",
    "type": "Symbol",
    "default": "OFF",
    "required": true,
    "unit": "NoUnit",
    "desc": "Time-step control based on the second-order derivative of pressure w.r.t. time."
   },
   {
    "name": "STDFLOWRATE",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "Sm3/s",
    "desc": "Volumetric flow rate at standard conditions."
   },
   {
    "name": "STEAMFRACTION",
    "type": "RealList",
    "default": "-1.0",
    "required": false,
    "unit": "-",
    "desc": "Fraction of total mass of H2O component in the gas phase. By default (=-1), the mass of H2O component is in the gas phase if the temperature is greater than the saturation temperature, otherwise, the mass of H2O component is distributed between the gas phase and the water phase according to the vapo"
   },
   {
    "name": "TEMPERATURE",
    "type": "Symbol",
    "default": "WALL",
    "required": true,
    "unit": "NoUnit",
    "desc": "Specify the desired temperature calculation option. OFF: No temperature calculation, initial values are used. ADIABATIC: No energy exchange with the walls. Adiabatic flow is assumed. UGIVEN: Total heat transfer coefficient for the pipe-wall is given. No wall temperatures are calculated. WALL: Heat t"
   },
   {
    "name": "TIME",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "s",
    "desc": "Time series for the SETPOINT key."
   },
   {
    "name": "TOTALINHIBFRACTION",
    "type": "RealList",
    "default": "0.0",
    "required": false,
    "unit": "-",
    "desc": "Mass fraction of inhibitor in total water (water phase+water vapor)."
   },
   {
    "name": "TOTALWATERFRACTION",
    "type": "RealList",
    "default": "-1.0",
    "required": false,
    "unit": "-",
    "desc": "Mass fraction of total water in the total source flow mixture. With a value of -1.0 the total water fraction is taken from the fluid table. Either this key or WATERFRACTION can be specified. For outflow, this key is ignored if GASFRACTION<0 (the water fraction in the source section is used)."
   },
   {
    "name": "TRACERAGE",
    "type": "RealList",
    "default": "0.0",
    "required": false,
    "unit": "s",
    "desc": "Age of tracer feed in source.One item per time and feed."
   },
   {
    "name": "TRACERFEED",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Tracer label that the tracer type variables are plotted for."
   },
   {
    "name": "TRACERMASSFLOW",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "kg/s",
    "desc": "Mass rate for each tracer feed. One item per time and feed."
   },
   {
    "name": "TRACERRESIDENCETIME",
    "type": "RealList",
    "default": "0.0",
    "required": false,
    "unit": "s",
    "desc": "Residence time of tracer feed in source. One item per time and feed."
   },
   {
    "name": "TRANSMITTER",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Transmitter for which the variable is to be plotted."
   },
   {
    "name": "TRANSMITTER",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Transmitter for which the variable is to be plotted."
   },
   {
    "name": "TYPE",
    "type": "Symbol",
    "default": "VERTICALPOINTS",
    "required": true,
    "unit": "NoUnit",
    "desc": "Type of ambient data input. If TYPE = VERTICALPOINTS, ambient heat transfer coefficient, ambient temperature, radiation and emissivity will be linearly interpolated in the vertical axis between AMBIENTDATA definitions. For TYPE = SIMPLEBURIED, only a single AMBIENTDATA can be defined but different a"
   },
   {
    "name": "UDFEED",
    "type": "Symbol",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Labels of User Defined (UD) feeds. The feeds must be defined by the UDFEEDFILE in FILES."
   },
   {
    "name": "UDGROUP",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "The User defined (UD) group to use"
   },
   {
    "name": "UDPVTFILE",
    "type": "StringList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Name of User Defined (UD) property file (used by the Plug-in module)"
   },
   {
    "name": "VARIABLE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "ValueUnitPair",
    "desc": "List of variables to be printed. Units may be specified."
   },
   {
    "name": "VARIABLE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "ValueUnitPair",
    "desc": "List of variables to be printed. Units may be specified."
   },
   {
    "name": "VARIABLE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "ValueUnitPair",
    "desc": "List of variables to be printed. Units may be specified."
   },
   {
    "name": "VARIABLE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "ValueUnitPair",
    "desc": "List of variables to be printed. Units may be specified."
   },
   {
    "name": "VELFRONT",
    "type": "Symbol",
    "default": "OFF",
    "required": true,
    "unit": "NoUnit",
    "desc": "Time-step control based on propagation of velocity change in section from one time step to the next."
   },
   {
    "name": "VELFRONTFACTOR",
    "type": "Real",
    "default": "0.05",
    "required": false,
    "unit": "NoUnit",
    "desc": "Tuning factor for propagation of velocity change time-step criterion."
   },
   {
    "name": "VELOCITY",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "m/s",
    "desc": "Speed of ambient fluid. If HOUTEROPTION is AIR, default is 4 m/s. If HOUTEROPTION is WATER, default is 1 m/s. Input can either be a single value (constant along bundle length), two values (length-interpolated) or given explicitly for each section."
   },
   {
    "name": "VELOCITYFACTOR",
    "type": "Real",
    "default": "0.05",
    "required": false,
    "unit": "NoUnit",
    "desc": "Tuning factor for velocity change time-step criterion."
   },
   {
    "name": "VISCOSITY",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "N-s/m2",
    "desc": "Viscosity of ambient fluid. If HOUTEROPTION is AIR, 1.78E-5 N-s/m2 is used. If HOUTEROPTION is WATER, 1.40E-3 N-s/m2 is used. Input can either be a single value (constant along bundle length), two values (length-interpolated) or given explicitly for each section."
   },
   {
    "name": "VOLUME",
    "type": "Symbol",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Geometric volume capacity of the pump in cm3. Given by MODEL and PITCH."
   },
   {
    "name": "WATERCMASS",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "kg/m3",
    "desc": "Normalized water masses for each component (volumefractions multiplied by density)"
   },
   {
    "name": "WATERCUT",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "-",
    "desc": "Watercut values corresponding to a given viscosity tuning factor (VISCMOD). Used if DISPERSIONVISC=OFF."
   },
   {
    "name": "WATERFRACEQ",
    "type": "RealList",
    "default": "1.0",
    "required": false,
    "unit": "-",
    "desc": "By default, the equilibrium water fraction of the total flow is used for the water flow in the compositional or the Black oil model (WATERFRACEQ=1), however the user may specify a fraction of the water equilibrium to be sent into the pipeline."
   },
   {
    "name": "WATERFRACTION",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "-",
    "desc": "Mass fraction of free water in the total source flow mixture. Either this key or TOTALWATERFRACTION can be specified. For outflow, this key is ignored if GASFRACTION<0 (the water fraction in the source section is used)."
   },
   {
    "name": "WAXFRACTION",
    "type": "RealList",
    "default": "1.0",
    "required": false,
    "unit": "-",
    "desc": "Scaling factor for determining the amount of wax forming components relative to HC mixture. The value must be in the range [0,1]. 1 means that the amount of wax forming components is equal to the values from the wax table.  Requires WAXDEPOSITION=ON under the OPTIONS keyword and access to the wax de"
   },
   {
    "name": "WGR",
    "type": "RealList",
    "default": "-1.0",
    "required": false,
    "unit": "Sm3/Sm3",
    "desc": "Ratio between water (including water in gas phase) and gas. By default, WGR from the PVT table is used."
   },
   {
    "name": "X",
    "type": "Real",
    "default": "0",
    "required": false,
    "unit": "m",
    "desc": "x-coordinate of node in network. Used for 3D graphics only."
   },
   {
    "name": "Y",
    "type": "Real",
    "default": "0",
    "required": false,
    "unit": "m",
    "desc": "y-coordinate (vertical axis) of node in network. Used for 3D graphics only."
   },
   {
    "name": "Z",
    "type": "Real",
    "default": "0",
    "required": false,
    "unit": "m",
    "desc": "z-coordinate of node in network. Used for 3D graphics only."
   }
  ]
 },
 "OverrideController": {
  "olgaBlock": "OverrideController",
  "cfBlock": null,
  "count": 18,
  "keywords": [
   {
    "name": "CLOSINGTIME",
    "type": "Real",
    "default": "10.0",
    "required": false,
    "unit": "s",
    "desc": "Time required to change valve settings or compressor speed from maximum to minimum value."
   },
   {
    "name": "DTPLOT",
    "type": "Real",
    "default": "0",
    "required": false,
    "unit": "s",
    "desc": "Interval for update of server data."
   },
   {
    "name": "EXPOSE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "NoUnit",
    "desc": "States which keys should be made available as input variables on the OPC server."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "MANUALOUTPUT",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Manual output."
   },
   {
    "name": "MAXCHANGE",
    "type": "Real",
    "default": "0.2",
    "required": false,
    "unit": "NoUnit",
    "desc": "Analog controller: Maximum allowed change in controller output signal from one time-step to the next. This restriction is used by the time-step control. If the change in output exceeds this value, OLGA will go back to the previous point in time and integrate with a shorter time-step. Digital control"
   },
   {
    "name": "MAXSIGNAL",
    "type": "Real",
    "default": "1.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Maximum output signal."
   },
   {
    "name": "MINSIGNAL",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Minimum output signal."
   },
   {
    "name": "MODE",
    "type": "SymbolList",
    "default": "EXTERNALSETPOINT",
    "required": true,
    "unit": "NoUnit",
    "desc": "AUTOMATIC: The setpoint is defined on the controller. MANUAL: The controller output is given by key MANUALOUTPUT. EXTERNALSIGNAL: The controller output is given by the controller connected to the SIGNAL terminal. EXTERNALSETPOINT the setpoint is given by the controller connected to the SETPOINT term"
   },
   {
    "name": "OPENINGTIME",
    "type": "Real",
    "default": "10.0",
    "required": false,
    "unit": "s",
    "desc": "Time required to change valve settings or compressor speed from minimum to maximum value."
   },
   {
    "name": "SAMPLETIME",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "s",
    "desc": "Time interval between each sampling of input. Activates digital controller option."
   },
   {
    "name": "SELECTIONMODE",
    "type": "Symbol",
    "default": "LOW",
    "required": true,
    "unit": "NoUnit",
    "desc": "An override controller selects either minimum or maximum of the signals from all the subcontrollers. Key SELECTIONMODE determines the selection of minimum or maximum signal."
   },
   {
    "name": "STROKETIME",
    "type": "Real",
    "default": "10.0",
    "required": false,
    "unit": "s",
    "desc": "Stroke or actuator time. Time required to change valve settings or compressor speed from minimum to maximum value and vice versa."
   },
   {
    "name": "TIME",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "s",
    "desc": "Time series for the SETPOINT key."
   },
   {
    "name": "TIMESTEPCONTROL",
    "type": "Symbol",
    "default": "ON",
    "required": true,
    "unit": "NoUnit",
    "desc": "If TIMESTEPCONTROL=OFF the time step control is bypassed. If STROKETIME is less than DTMIN the time step control is also bypassed."
   },
   {
    "name": "VARIABLE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "ValueUnitPair",
    "desc": "List of variables to be printed. Units may be specified."
   },
   {
    "name": "VARIABLE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "ValueUnitPair",
    "desc": "List of variables to be printed. Units may be specified."
   },
   {
    "name": "VARIABLE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "ValueUnitPair",
    "desc": "List of variables to be printed. Units may be specified."
   }
  ]
 },
 "PIDController": {
  "olgaBlock": "PIDController",
  "cfBlock": null,
  "count": 27,
  "keywords": [
   {
    "name": "AMPLIFICATION",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "PID amplification factor. If the non-linear option is chosen, this is an array as a function of the ERROR array."
   },
   {
    "name": "BIAS",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Initial output signal."
   },
   {
    "name": "CLOSINGTIME",
    "type": "Real",
    "default": "10.0",
    "required": false,
    "unit": "s",
    "desc": "Time required to change valve settings or compressor speed from maximum to minimum value."
   },
   {
    "name": "DEFAULTINPUT",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Setpoint for INACTIVEMODE=DEFAULTMODE."
   },
   {
    "name": "DELAY",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "s",
    "desc": "Time from when the measured value is read to when it is used by the controller."
   },
   {
    "name": "DERIVATIVECONST",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "s",
    "desc": "Coefficient in front of the derivative term of a PID controller."
   },
   {
    "name": "DTPLOT",
    "type": "Real",
    "default": "0",
    "required": false,
    "unit": "s",
    "desc": "Interval for update of server data."
   },
   {
    "name": "ERROR",
    "type": "RealList",
    "default": "0.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Activate the non-linear option for the PID. Coefficients are given as an array of values representing each value in ERROR. Error is the deviation."
   },
   {
    "name": "EXPOSE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "NoUnit",
    "desc": "States which keys should be made available as input variables on the OPC server."
   },
   {
    "name": "INACTIVEMODE",
    "type": "Symbol",
    "default": "NORMAL",
    "required": true,
    "unit": "NoUnit",
    "desc": "Specifies how the controller acts when it is deactivated by a selector or override controller. ONHOLD: Keeps output value from before the controller was deactivated. INTERLOCK: The cascade controller gets feedback on the output signal calculated by the connected controller. When the cascade controll"
   },
   {
    "name": "INTEGRALCONST",
    "type": "Real",
    "default": "1.0E+10",
    "required": false,
    "unit": "s",
    "desc": "Coefficient in front of the integral of PID controllers. It represents a characteristic time. N.b., it is the inverse of the coefficient which appears in the expression for the output signal. If the non-linear option is chosen, this is an array as a function of the ERROR array."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "MANUALOUTPUT",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Manual output."
   },
   {
    "name": "MAXCHANGE",
    "type": "Real",
    "default": "0.2",
    "required": false,
    "unit": "NoUnit",
    "desc": "Analog controller: Maximum allowed change in controller output signal from one time-step to the next. This restriction is used by the time-step control. If the change in output exceeds this value, OLGA will go back to the previous point in time and integrate with a shorter time-step. Digital control"
   },
   {
    "name": "MAXSIGNAL",
    "type": "Real",
    "default": "1.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Maximum output signal."
   },
   {
    "name": "MINSIGNAL",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Minimum output signal."
   },
   {
    "name": "MODE",
    "type": "SymbolList",
    "default": "EXTERNALSETPOINT",
    "required": true,
    "unit": "NoUnit",
    "desc": "AUTOMATIC: The setpoint is defined on the controller. MANUAL: The controller output is given by key MANUALOUTPUT. EXTERNALSIGNAL: The controller output is given by the controller connected to the SIGNAL terminal. EXTERNALSETPOINT the setpoint is given by the controller connected to the SETPOINT term"
   },
   {
    "name": "NORMRANGE",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "For normalized controllers (used together with AMPLIFICATION). Indicates measuring range for input to controller."
   },
   {
    "name": "OPENINGTIME",
    "type": "Real",
    "default": "10.0",
    "required": false,
    "unit": "s",
    "desc": "Time required to change valve settings or compressor speed from minimum to maximum value."
   },
   {
    "name": "SAMPLETIME",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "s",
    "desc": "Time interval between each sampling of input. Activates digital controller option."
   },
   {
    "name": "SETPOINT",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Setpoint values."
   },
   {
    "name": "STROKETIME",
    "type": "Real",
    "default": "10.0",
    "required": false,
    "unit": "s",
    "desc": "Stroke or actuator time. Time required to change valve settings or compressor speed from minimum to maximum value and vice versa."
   },
   {
    "name": "TIME",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "s",
    "desc": "Time series for the SETPOINT key."
   },
   {
    "name": "TIMESTEPCONTROL",
    "type": "Symbol",
    "default": "ON",
    "required": true,
    "unit": "NoUnit",
    "desc": "If TIMESTEPCONTROL=OFF the time step control is bypassed. If STROKETIME is less than DTMIN the time step control is also bypassed."
   },
   {
    "name": "VARIABLE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "ValueUnitPair",
    "desc": "List of variables to be printed. Units may be specified."
   },
   {
    "name": "VARIABLE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "ValueUnitPair",
    "desc": "List of variables to be printed. Units may be specified."
   },
   {
    "name": "VARIABLE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "ValueUnitPair",
    "desc": "List of variables to be printed. Units may be specified."
   }
  ]
 },
 "PSVController": {
  "olgaBlock": "PSVController",
  "cfBlock": null,
  "count": 21,
  "keywords": [
   {
    "name": "CLOSINGTIME",
    "type": "Real",
    "default": "10.0",
    "required": false,
    "unit": "s",
    "desc": "Time required to change valve settings or compressor speed from maximum to minimum value."
   },
   {
    "name": "DELAY",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "s",
    "desc": "Time from when the measured value is read to when it is used by the controller."
   },
   {
    "name": "DTPLOT",
    "type": "Real",
    "default": "0",
    "required": false,
    "unit": "s",
    "desc": "Interval for update of server data."
   },
   {
    "name": "EXPOSE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "NoUnit",
    "desc": "States which keys should be made available as input variables on the OPC server."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "MANUALOUTPUT",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Manual output."
   },
   {
    "name": "MAXCHANGE",
    "type": "Real",
    "default": "0.2",
    "required": false,
    "unit": "NoUnit",
    "desc": "Analog controller: Maximum allowed change in controller output signal from one time-step to the next. This restriction is used by the time-step control. If the change in output exceeds this value, OLGA will go back to the previous point in time and integrate with a shorter time-step. Digital control"
   },
   {
    "name": "MAXSIGNAL",
    "type": "Real",
    "default": "1.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Maximum output signal."
   },
   {
    "name": "MINSIGNAL",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Minimum output signal."
   },
   {
    "name": "MODE",
    "type": "SymbolList",
    "default": "EXTERNALSETPOINT",
    "required": true,
    "unit": "NoUnit",
    "desc": "AUTOMATIC: The setpoint is defined on the controller. MANUAL: The controller output is given by key MANUALOUTPUT. EXTERNALSIGNAL: The controller output is given by the controller connected to the SIGNAL terminal. EXTERNALSETPOINT the setpoint is given by the controller connected to the SETPOINT term"
   },
   {
    "name": "OPENINGTIME",
    "type": "Real",
    "default": "10.0",
    "required": false,
    "unit": "s",
    "desc": "Time required to change valve settings or compressor speed from minimum to maximum value."
   },
   {
    "name": "OPENMODE",
    "type": "Symbol",
    "default": "ABOVE",
    "required": true,
    "unit": "NoUnit",
    "desc": "Either ABOVE or BELOW depending on whether the valve is to close when the signal goes above or below the setpoint."
   },
   {
    "name": "RESET",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "The valve closes if the input variable gets below or exceeds the reset value depending on OPENMODE. The list refers to the list of measured signals."
   },
   {
    "name": "SAMPLETIME",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "s",
    "desc": "Time interval between each sampling of input. Activates digital controller option."
   },
   {
    "name": "SETPOINT",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Setpoint values."
   },
   {
    "name": "STROKETIME",
    "type": "Real",
    "default": "10.0",
    "required": false,
    "unit": "s",
    "desc": "Stroke or actuator time. Time required to change valve settings or compressor speed from minimum to maximum value and vice versa."
   },
   {
    "name": "TIME",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "s",
    "desc": "Time series for the SETPOINT key."
   },
   {
    "name": "TIMESTEPCONTROL",
    "type": "Symbol",
    "default": "ON",
    "required": true,
    "unit": "NoUnit",
    "desc": "If TIMESTEPCONTROL=OFF the time step control is bypassed. If STROKETIME is less than DTMIN the time step control is also bypassed."
   },
   {
    "name": "VARIABLE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "ValueUnitPair",
    "desc": "List of variables to be printed. Units may be specified."
   },
   {
    "name": "VARIABLE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "ValueUnitPair",
    "desc": "List of variables to be printed. Units may be specified."
   },
   {
    "name": "VARIABLE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "ValueUnitPair",
    "desc": "List of variables to be printed. Units may be specified."
   }
  ]
 },
 "PhaseSplitNode": {
  "olgaBlock": "PhaseSplitNode",
  "cfBlock": "junction",
  "count": 30,
  "keywords": [
   {
    "name": "DRILLINGFLUID",
    "type": "Symbol",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Refer to the drilling fluid defined by the keyword DRILLINGFLUID. Requires access to the Wells module."
   },
   {
    "name": "DTPLOT",
    "type": "Real",
    "default": "0",
    "required": false,
    "unit": "s",
    "desc": "Interval for update of server data."
   },
   {
    "name": "DTPLOT",
    "type": "Real",
    "default": "0",
    "required": false,
    "unit": "s",
    "desc": "Interval for update of server data."
   },
   {
    "name": "FEEDMASSFRACTION",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "-",
    "desc": "Mass fraction of each feed (used when pressure driven source is defined). One item per time and feed."
   },
   {
    "name": "FEEDMOLEFRACTION",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "-",
    "desc": "Mole fraction of each feed (used when pressure driven source is defined). One item per time and feed."
   },
   {
    "name": "FEEDNAME",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Labels of feeds in the mass source defining the fluid composition. Requires COMPOSITIONAL=ON or BLACKOIL under the OPTIONS keyword."
   },
   {
    "name": "FEEDVOLFRACTION",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "-",
    "desc": "Volume fraction of each feed given in FEEDNAME for choke model (only for Blackoil model)."
   },
   {
    "name": "FLUID",
    "type": "Symbol",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Label or number of the fluid table to apply for this branch. If a keyword based pvt-file is used, FLUID has to be the LABEL given in the pvt-file, i.e., numbering is not valid for this format."
   },
   {
    "name": "INFO",
    "type": "String",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "General information about the case."
   },
   {
    "name": "INHIBFRACTION",
    "type": "RealList",
    "default": "0.0",
    "required": false,
    "unit": "-",
    "desc": "Mass fraction of inhibitor in the water phase."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "OUTPUT",
    "type": "SymbolList",
    "default": "<None>",
    "required": true,
    "unit": "NoUnit",
    "desc": "Choose visibility for output variable. <None>: Output is only used internally for signal connections. OPC: The output will be visible on the OPC server (if SERVEROPTIONS is specified). FILE: Output is written to the trend plot file."
   },
   {
    "name": "PARTICLEFRACTION",
    "type": "RealList",
    "default": "0.0",
    "required": false,
    "unit": "-",
    "desc": "Mass fraction of solid particles in total mixture. If a PARTICLES keyword is not specified in Library, default values for the density and diameter of the particles are used (see documentation of PARTICLES keyword)."
   },
   {
    "name": "PRESSURE",
    "type": "Symbol",
    "default": "OFF",
    "required": true,
    "unit": "NoUnit",
    "desc": "Time-step control based on the second-order derivative of pressure w.r.t. time."
   },
   {
    "name": "STEAMFRACTION",
    "type": "RealList",
    "default": "-1.0",
    "required": false,
    "unit": "-",
    "desc": "Fraction of total mass of H2O component in the gas phase. By default (=-1), the mass of H2O component is in the gas phase if the temperature is greater than the saturation temperature, otherwise, the mass of H2O component is distributed between the gas phase and the water phase according to the vapo"
   },
   {
    "name": "TEMPERATURE",
    "type": "Symbol",
    "default": "WALL",
    "required": true,
    "unit": "NoUnit",
    "desc": "Specify the desired temperature calculation option. OFF: No temperature calculation, initial values are used. ADIABATIC: No energy exchange with the walls. Adiabatic flow is assumed. UGIVEN: Total heat transfer coefficient for the pipe-wall is given. No wall temperatures are calculated. WALL: Heat t"
   },
   {
    "name": "TRANSMITTER",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Transmitter for which the variable is to be plotted."
   },
   {
    "name": "TRANSMITTER",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Transmitter for which the variable is to be plotted."
   },
   {
    "name": "UDPVTFILE",
    "type": "StringList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Name of User Defined (UD) property file (used by the Plug-in module)"
   },
   {
    "name": "VARIABLE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "ValueUnitPair",
    "desc": "List of variables to be printed. Units may be specified."
   },
   {
    "name": "VARIABLE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "ValueUnitPair",
    "desc": "List of variables to be printed. Units may be specified."
   },
   {
    "name": "VARIABLE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "ValueUnitPair",
    "desc": "List of variables to be printed. Units may be specified."
   },
   {
    "name": "VARIABLE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "ValueUnitPair",
    "desc": "List of variables to be printed. Units may be specified."
   },
   {
    "name": "VOIDFRACTION",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "-",
    "desc": "Initial (in-situ) void fraction in each section."
   },
   {
    "name": "VOLUME",
    "type": "Symbol",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Geometric volume capacity of the pump in cm3. Given by MODEL and PITCH."
   },
   {
    "name": "WATERCUT",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "-",
    "desc": "Watercut values corresponding to a given viscosity tuning factor (VISCMOD). Used if DISPERSIONVISC=OFF."
   },
   {
    "name": "X",
    "type": "Real",
    "default": "0",
    "required": false,
    "unit": "m",
    "desc": "x-coordinate of node in network. Used for 3D graphics only."
   },
   {
    "name": "Y",
    "type": "Real",
    "default": "0",
    "required": false,
    "unit": "m",
    "desc": "y-coordinate (vertical axis) of node in network. Used for 3D graphics only."
   },
   {
    "name": "Z",
    "type": "Real",
    "default": "0",
    "required": false,
    "unit": "m",
    "desc": "z-coordinate of node in network. Used for 3D graphics only."
   }
  ]
 },
 "STDController": {
  "olgaBlock": "STDController",
  "cfBlock": null,
  "count": 20,
  "keywords": [
   {
    "name": "CGR",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "Sm3/Sm3",
    "desc": "Condensate-gas ratio. By default, CGR from the PVT table is used."
   },
   {
    "name": "DTPLOT",
    "type": "Real",
    "default": "0",
    "required": false,
    "unit": "s",
    "desc": "Interval for update of server data."
   },
   {
    "name": "EXPOSE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "NoUnit",
    "desc": "States which keys should be made available as input variables on the OPC server."
   },
   {
    "name": "FEEDMASSFRACTION",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "-",
    "desc": "Mass fraction of each feed (used when pressure driven source is defined). One item per time and feed."
   },
   {
    "name": "FEEDMOLEFRACTION",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "-",
    "desc": "Mole fraction of each feed (used when pressure driven source is defined). One item per time and feed."
   },
   {
    "name": "FEEDNAME",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Labels of feeds in the mass source defining the fluid composition. Requires COMPOSITIONAL=ON or BLACKOIL under the OPTIONS keyword."
   },
   {
    "name": "FEEDVOLFRACTION",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "-",
    "desc": "Volume fraction of each feed given in FEEDNAME for choke model (only for Blackoil model)."
   },
   {
    "name": "FLUID",
    "type": "Symbol",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Label or number of the fluid table to apply for this branch. If a keyword based pvt-file is used, FLUID has to be the LABEL given in the pvt-file, i.e., numbering is not valid for this format."
   },
   {
    "name": "GLR",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "Sm3/Sm3",
    "desc": "Gas/liquid ratio. Alternative to GOR."
   },
   {
    "name": "GOR",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "Sm3/Sm3",
    "desc": "Gas/oil ratio. The GOR should not be larger than 1000 Sm3/Sm3."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "MOLWEIGHT",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "kg/kmol",
    "desc": "Molecular weight of equivalent gas (total flow). By default, the gas density at standard conditions from the PVT table is used to determine the molecular weight."
   },
   {
    "name": "OUTPUTUNIT",
    "type": "Symbol",
    "default": "Sm3/s",
    "required": false,
    "unit": "NoUnit",
    "desc": "Unit of controller output."
   },
   {
    "name": "PHASE",
    "type": "Symbol",
    "default": "THREE",
    "required": true,
    "unit": "NoUnit",
    "desc": "Define the number of phases to be simulated. In OLGA 6 the only option is THREE."
   },
   {
    "name": "UDPVTFILE",
    "type": "StringList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Name of User Defined (UD) property file (used by the Plug-in module)"
   },
   {
    "name": "VARIABLE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "ValueUnitPair",
    "desc": "List of variables to be printed. Units may be specified."
   },
   {
    "name": "VARIABLE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "ValueUnitPair",
    "desc": "List of variables to be printed. Units may be specified."
   },
   {
    "name": "VARIABLE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "ValueUnitPair",
    "desc": "List of variables to be printed. Units may be specified."
   },
   {
    "name": "WATERCUT",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "-",
    "desc": "Watercut values corresponding to a given viscosity tuning factor (VISCMOD). Used if DISPERSIONVISC=OFF."
   },
   {
    "name": "WGR",
    "type": "RealList",
    "default": "-1.0",
    "required": false,
    "unit": "Sm3/Sm3",
    "desc": "Ratio between water (including water in gas phase) and gas. By default, WGR from the PVT table is used."
   }
  ]
 },
 "ScalerController": {
  "olgaBlock": "ScalerController",
  "cfBlock": null,
  "count": 17,
  "keywords": [
   {
    "name": "BIAS",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Initial output signal."
   },
   {
    "name": "CLOSINGTIME",
    "type": "Real",
    "default": "10.0",
    "required": false,
    "unit": "s",
    "desc": "Time required to change valve settings or compressor speed from maximum to minimum value."
   },
   {
    "name": "DELAY",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "s",
    "desc": "Time from when the measured value is read to when it is used by the controller."
   },
   {
    "name": "DTPLOT",
    "type": "Real",
    "default": "0",
    "required": false,
    "unit": "s",
    "desc": "Interval for update of server data."
   },
   {
    "name": "EXPOSE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "NoUnit",
    "desc": "States which keys should be made available as input variables on the OPC server."
   },
   {
    "name": "HIGHLIMIT",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "High limit for measured signal."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "LOWLIMIT",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Low limit for measured signal."
   },
   {
    "name": "MAXCHANGE",
    "type": "Real",
    "default": "0.2",
    "required": false,
    "unit": "NoUnit",
    "desc": "Analog controller: Maximum allowed change in controller output signal from one time-step to the next. This restriction is used by the time-step control. If the change in output exceeds this value, OLGA will go back to the previous point in time and integrate with a shorter time-step. Digital control"
   },
   {
    "name": "MAXSIGNAL",
    "type": "Real",
    "default": "1.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Maximum output signal."
   },
   {
    "name": "MINSIGNAL",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Minimum output signal."
   },
   {
    "name": "OPENINGTIME",
    "type": "Real",
    "default": "10.0",
    "required": false,
    "unit": "s",
    "desc": "Time required to change valve settings or compressor speed from minimum to maximum value."
   },
   {
    "name": "STROKETIME",
    "type": "Real",
    "default": "10.0",
    "required": false,
    "unit": "s",
    "desc": "Stroke or actuator time. Time required to change valve settings or compressor speed from minimum to maximum value and vice versa."
   },
   {
    "name": "TIMESTEPCONTROL",
    "type": "Symbol",
    "default": "ON",
    "required": true,
    "unit": "NoUnit",
    "desc": "If TIMESTEPCONTROL=OFF the time step control is bypassed. If STROKETIME is less than DTMIN the time step control is also bypassed."
   },
   {
    "name": "VARIABLE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "ValueUnitPair",
    "desc": "List of variables to be printed. Units may be specified."
   },
   {
    "name": "VARIABLE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "ValueUnitPair",
    "desc": "List of variables to be printed. Units may be specified."
   },
   {
    "name": "VARIABLE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "ValueUnitPair",
    "desc": "List of variables to be printed. Units may be specified."
   }
  ]
 },
 "SelectorController": {
  "olgaBlock": "SelectorController",
  "cfBlock": null,
  "count": 20,
  "keywords": [
   {
    "name": "CLOSINGTIME",
    "type": "Real",
    "default": "10.0",
    "required": false,
    "unit": "s",
    "desc": "Time required to change valve settings or compressor speed from maximum to minimum value."
   },
   {
    "name": "DTPLOT",
    "type": "Real",
    "default": "0",
    "required": false,
    "unit": "s",
    "desc": "Interval for update of server data."
   },
   {
    "name": "EXPOSE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "NoUnit",
    "desc": "States which keys should be made available as input variables on the OPC server."
   },
   {
    "name": "HIGHLIMIT",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "High limit for measured signal."
   },
   {
    "name": "INITIALCONTROLLER",
    "type": "Symbol",
    "default": "",
    "required": true,
    "unit": "NoUnit",
    "desc": "Active sub-controller at the start of the simulation. Has to refer to a SUBCON terminal."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "LOWLIMIT",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Low limit for measured signal."
   },
   {
    "name": "MANUALOUTPUT",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Manual output."
   },
   {
    "name": "MAXCHANGE",
    "type": "Real",
    "default": "0.2",
    "required": false,
    "unit": "NoUnit",
    "desc": "Analog controller: Maximum allowed change in controller output signal from one time-step to the next. This restriction is used by the time-step control. If the change in output exceeds this value, OLGA will go back to the previous point in time and integrate with a shorter time-step. Digital control"
   },
   {
    "name": "MAXSIGNAL",
    "type": "Real",
    "default": "1.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Maximum output signal."
   },
   {
    "name": "MINSIGNAL",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Minimum output signal."
   },
   {
    "name": "MODE",
    "type": "SymbolList",
    "default": "EXTERNALSETPOINT",
    "required": true,
    "unit": "NoUnit",
    "desc": "AUTOMATIC: The setpoint is defined on the controller. MANUAL: The controller output is given by key MANUALOUTPUT. EXTERNALSIGNAL: The controller output is given by the controller connected to the SIGNAL terminal. EXTERNALSETPOINT the setpoint is given by the controller connected to the SETPOINT term"
   },
   {
    "name": "OPENINGTIME",
    "type": "Real",
    "default": "10.0",
    "required": false,
    "unit": "s",
    "desc": "Time required to change valve settings or compressor speed from minimum to maximum value."
   },
   {
    "name": "SAMPLETIME",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "s",
    "desc": "Time interval between each sampling of input. Activates digital controller option."
   },
   {
    "name": "STROKETIME",
    "type": "Real",
    "default": "10.0",
    "required": false,
    "unit": "s",
    "desc": "Stroke or actuator time. Time required to change valve settings or compressor speed from minimum to maximum value and vice versa."
   },
   {
    "name": "TIME",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "s",
    "desc": "Time series for the SETPOINT key."
   },
   {
    "name": "TIMESTEPCONTROL",
    "type": "Symbol",
    "default": "ON",
    "required": true,
    "unit": "NoUnit",
    "desc": "If TIMESTEPCONTROL=OFF the time step control is bypassed. If STROKETIME is less than DTMIN the time step control is also bypassed."
   },
   {
    "name": "VARIABLE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "ValueUnitPair",
    "desc": "List of variables to be printed. Units may be specified."
   },
   {
    "name": "VARIABLE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "ValueUnitPair",
    "desc": "List of variables to be printed. Units may be specified."
   },
   {
    "name": "VARIABLE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "ValueUnitPair",
    "desc": "List of variables to be printed. Units may be specified."
   }
  ]
 },
 "Separator": {
  "olgaBlock": "Separator",
  "cfBlock": "separator",
  "count": 42,
  "keywords": [
   {
    "name": "DIAMETER",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Hydraulic diameter of the pipe. Equivalent to the pipe's inner diameter for normal pipe flow."
   },
   {
    "name": "DRILLINGFLUID",
    "type": "Symbol",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Refer to the drilling fluid defined by the keyword DRILLINGFLUID. Requires access to the Wells module."
   },
   {
    "name": "DTPLOT",
    "type": "Real",
    "default": "0",
    "required": false,
    "unit": "s",
    "desc": "Interval for update of server data."
   },
   {
    "name": "DTPLOT",
    "type": "Real",
    "default": "0",
    "required": false,
    "unit": "s",
    "desc": "Interval for update of server data."
   },
   {
    "name": "EFFHIGH",
    "type": "Real",
    "default": "0.995",
    "required": false,
    "unit": "-",
    "desc": "Liquid volume fraction when the efficiency goes toward zero and the separator is treated as a normal section."
   },
   {
    "name": "EFFICIENCY",
    "type": "RealList",
    "default": "0.1",
    "required": false,
    "unit": "-",
    "desc": "The fraction of the drill string power required to cut rock."
   },
   {
    "name": "EFFLOW",
    "type": "Real",
    "default": "0.995",
    "required": false,
    "unit": "-",
    "desc": "Liquid volume fraction when the efficiency is reduced."
   },
   {
    "name": "FEEDMASSFRACTION",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "-",
    "desc": "Mass fraction of each feed (used when pressure driven source is defined). One item per time and feed."
   },
   {
    "name": "FEEDMOLEFRACTION",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "-",
    "desc": "Mole fraction of each feed (used when pressure driven source is defined). One item per time and feed."
   },
   {
    "name": "FEEDNAME",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Labels of feeds in the mass source defining the fluid composition. Requires COMPOSITIONAL=ON or BLACKOIL under the OPTIONS keyword."
   },
   {
    "name": "FEEDVOLFRACTION",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "-",
    "desc": "Volume fraction of each feed given in FEEDNAME for choke model (only for Blackoil model)."
   },
   {
    "name": "FLUID",
    "type": "Symbol",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Label or number of the fluid table to apply for this branch. If a keyword based pvt-file is used, FLUID has to be the LABEL given in the pvt-file, i.e., numbering is not valid for this format."
   },
   {
    "name": "HHWATHOLDUP",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "-",
    "desc": "Water hold-up upper limit. If the water hold-up exceeds this value water will be drained together with oil through the oil drain."
   },
   {
    "name": "HHWATLEVEL",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Water level upper limit. If the water level exceeds this value water will be drained together with oil through the oil drain."
   },
   {
    "name": "INITOILLEVEL",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "The initial oil level."
   },
   {
    "name": "INITPRESSURE",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "Pa",
    "desc": "Initial pressure."
   },
   {
    "name": "INITTEMPERATURE",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "C",
    "desc": "Initial temperature."
   },
   {
    "name": "INITWATLEVEL",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "m",
    "desc": "The initial water level."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "LENGTH",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Length of the pipe."
   },
   {
    "name": "LEVELTABLE",
    "type": "Symbol",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Label of the table where the relation between level (height) in the separator and volume of the separator is given."
   },
   {
    "name": "OILTCONST",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "s",
    "desc": "Time constant for separation of oil from water."
   },
   {
    "name": "ORIENTATION",
    "type": "Symbol",
    "default": "",
    "required": true,
    "unit": "NoUnit",
    "desc": "Orientation of the separator.."
   },
   {
    "name": "OUTPUT",
    "type": "SymbolList",
    "default": "<None>",
    "required": true,
    "unit": "NoUnit",
    "desc": "Choose visibility for output variable. <None>: Output is only used internally for signal connections. OPC: The output will be visible on the OPC server (if SERVEROPTIONS is specified). FILE: Output is written to the trend plot file."
   },
   {
    "name": "PARTICLEFRACTION",
    "type": "RealList",
    "default": "0.0",
    "required": false,
    "unit": "-",
    "desc": "Mass fraction of solid particles in total mixture. If a PARTICLES keyword is not specified in Library, default values for the density and diameter of the particles are used (see documentation of PARTICLES keyword)."
   },
   {
    "name": "PHASE",
    "type": "Symbol",
    "default": "THREE",
    "required": true,
    "unit": "NoUnit",
    "desc": "Define the number of phases to be simulated. In OLGA 6 the only option is THREE."
   },
   {
    "name": "SURFACEAREA",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "m2",
    "desc": "Surface area of the separator."
   },
   {
    "name": "TAMBIENT",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "C",
    "desc": "Ambient temperature. Input can either be a single value (constant along bundle length) or given explicitly for each section."
   },
   {
    "name": "TIME",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "s",
    "desc": "Time series for the SETPOINT key."
   },
   {
    "name": "TRANSMITTER",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Transmitter for which the variable is to be plotted."
   },
   {
    "name": "TRANSMITTER",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Transmitter for which the variable is to be plotted."
   },
   {
    "name": "UDPVTFILE",
    "type": "StringList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Name of User Defined (UD) property file (used by the Plug-in module)"
   },
   {
    "name": "UVALUE",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "W/m2-C",
    "desc": "Overall heat transfer coefficient given by user based on the inner pipe diameter."
   },
   {
    "name": "VARIABLE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "ValueUnitPair",
    "desc": "List of variables to be printed. Units may be specified."
   },
   {
    "name": "VARIABLE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "ValueUnitPair",
    "desc": "List of variables to be printed. Units may be specified."
   },
   {
    "name": "VARIABLE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "ValueUnitPair",
    "desc": "List of variables to be printed. Units may be specified."
   },
   {
    "name": "VARIABLE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "ValueUnitPair",
    "desc": "List of variables to be printed. Units may be specified."
   },
   {
    "name": "WATTCONST",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "s",
    "desc": "Time constant for separation of water from oil."
   },
   {
    "name": "X",
    "type": "Real",
    "default": "0",
    "required": false,
    "unit": "m",
    "desc": "x-coordinate of node in network. Used for 3D graphics only."
   },
   {
    "name": "Y",
    "type": "Real",
    "default": "0",
    "required": false,
    "unit": "m",
    "desc": "y-coordinate (vertical axis) of node in network. Used for 3D graphics only."
   },
   {
    "name": "Z",
    "type": "Real",
    "default": "0",
    "required": false,
    "unit": "m",
    "desc": "z-coordinate of node in network. Used for 3D graphics only."
   }
  ]
 },
 "SolidBundle": {
  "olgaBlock": "SolidBundle",
  "cfBlock": "wax",
  "count": 63,
  "keywords": [
   {
    "name": "ABSPOSITION",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Position where the variable will be plotted. Absolute position. Distance from bundle start position"
   },
   {
    "name": "ABSPOSITION",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Position where the variable will be plotted. Absolute position. Distance from bundle start position"
   },
   {
    "name": "ANNULUS",
    "type": "Symbol",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Label of an annulus that reside inside the BUNDLE."
   },
   {
    "name": "CAPACITY",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "J/kg-C",
    "desc": "Heat capacity of ambient fluid. If HOUTEROPTION is AIR, 1005 J/KG-K is used. If HOUTEROPTION is WATER, 3978 J/KG-K is used. Input can either be a single value (constant along bundle length), two values (length-interpolated) or given explicitly for each section."
   },
   {
    "name": "CONDUCTIVITY",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "W/m-C",
    "desc": "Thermal conductivity of ambient fluid. If HOUTEROPTION is AIR, 0.0251 W/mK is used. If HOUTEROPTION is WATER, 0.587 W/mK is used. Input can either be a single value (constant along bundle length), two values (length-interpolated) or given explicitly for each section."
   },
   {
    "name": "CONTROLLERLABEL",
    "type": "Symbol",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Name of controller for electric heating"
   },
   {
    "name": "DELTAT",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "s",
    "desc": "Time-step in thermal calculations."
   },
   {
    "name": "DENSITY",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "kg/m3",
    "desc": "Density of ambient fluid. If HOUTEROPTION is AIR, 1.217 kg/m3 is used. If HOUTEROPTION is WATER, 1028.4 kg/m3 is used. Input can either be a single value (constant along bundle length), two values (length-interpolated) or given explicitly for each section."
   },
   {
    "name": "DTPLOT",
    "type": "Real",
    "default": "0",
    "required": false,
    "unit": "s",
    "desc": "Interval for update of server data."
   },
   {
    "name": "DTPLOT",
    "type": "Real",
    "default": "0",
    "required": false,
    "unit": "s",
    "desc": "Interval for update of server data."
   },
   {
    "name": "EMISSIVITY",
    "type": "Real",
    "default": "0",
    "required": false,
    "unit": "-",
    "desc": "The emissivity is a measure of the ability of a material to emit heat by radiation. It is given as the ratio of energy radiated by a particular material to energy radiated by a black body at the same temperature."
   },
   {
    "name": "EXPANSION",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "1/C",
    "desc": "Thermal expansion coefficient of ambient fluid. If HOUTEROPTION is AIR, 3.47E-3 1/K is used. If HOUTEROPTION is WATER, 1.72E-4 1/K is used. Input can either be a single value (constant along bundle length), two values (length-interpolated) or given explicitly for each section."
   },
   {
    "name": "FLOWPATH",
    "type": "Symbol",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Label of a FLOWPATH that resides inside the BUNDLE."
   },
   {
    "name": "FLUIDBUNDLE",
    "type": "Symbol",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Label of a bundle that resides inside the BUNDLE."
   },
   {
    "name": "FROM",
    "type": "Symbol",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Label of the POSITION on the FLOWPATH where it enters the BUNDLE."
   },
   {
    "name": "HAMBIENT",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "W/m2-C",
    "desc": "Mean heat transfer coefficient on outer wall surface. Input can either be a single value (constant along bundle length) or given explicitly for each section."
   },
   {
    "name": "HAMBIENTTABLE",
    "type": "Symbol",
    "default": "",
    "required": false,
    "unit": "W/m2-C",
    "desc": "Table with mean heat transfer coefficient on outer wall surface. Type of table determines the INTERPOLATION used assigning values. If position is outside XVALUE in table, the coefficient is held constant."
   },
   {
    "name": "HOUTEROPTION",
    "type": "Symbol",
    "default": "HGIVEN",
    "required": true,
    "unit": "NoUnit",
    "desc": "Option for ambient heat transfer coefficient."
   },
   {
    "name": "INHAMBIENT",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "W/m2-C",
    "desc": "Overall heat transfer coefficient at the inlet of the first pipe in a pipeline section where interpolation is used for overall heat transfer coefficient."
   },
   {
    "name": "INTAMBIENT",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "C",
    "desc": "Ambient temperature at the inlet of the first pipe in a branch where interpolation is used for ambient temperature."
   },
   {
    "name": "INTERPOLATION",
    "type": "Symbol",
    "default": "SECTIONWISE",
    "required": true,
    "unit": "NoUnit",
    "desc": "Type of interpolation used to calculate the ambient temperature and outer heat transfer coefficient. Note that the INTERPOLATION key is not used in TAMBIENTTABLE and HAMBIENTTABLE, as the interpolation is given by the type of table. Also outer heat transfer coefficient is only affected by the INTERP"
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "LINE",
    "type": "Symbol",
    "default": "NO",
    "required": true,
    "unit": "NoUnit",
    "desc": "NO: Three-phase flow. YES: Use a single-phase fluid in the flowline."
   },
   {
    "name": "MESHFINENESS",
    "type": "Integer",
    "default": "32",
    "required": false,
    "unit": "NoUnit",
    "desc": "The number of nodes on the largest SHAPE in the SOLIDBUNDLE. The higher the number the finer the mesh. Minimum value is 32 and it will always be rounded down to nearest multiple of 32."
   },
   {
    "name": "OUTERHVALUE",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "W/m2-C",
    "desc": "Heat transfer coefficient at the wall surface of a branch to the bulk fluid in the carrier line. Forced/free convection will be applied if this key is not defined."
   },
   {
    "name": "OUTHAMBIENT",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "W/m2-C",
    "desc": "Overall heat transfer coefficient at the outlet of the last pipe in a pipeline section where interpolation is used for overall heat transfer coefficient."
   },
   {
    "name": "OUTTAMBIENT",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "C",
    "desc": "Ambient temperature at the outlet of the last pipe in a pipeline section where interpolation is used for ambient temperature."
   },
   {
    "name": "PLOTTING",
    "type": "Symbol",
    "default": "ON",
    "required": true,
    "unit": "NoUnit",
    "desc": "Key for turning ON/OFF detailed plot of Finite Element results in .osi file"
   },
   {
    "name": "POWER",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "W/m",
    "desc": "Power per unit length for the electric heating time series."
   },
   {
    "name": "RADIATION",
    "type": "RealList",
    "default": "0",
    "required": false,
    "unit": "W/m2",
    "desc": "Heat flux into solid due to external radiation."
   },
   {
    "name": "RADIATIONSERIES",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "W/m2",
    "desc": "List of reference to TIMESERIES keywords. The value of each time series is scaled with a corresponding factor in RADIATIONSERIESFACTOR and added to the heat flux defined in RADIATION."
   },
   {
    "name": "RADIATIONSERIESFACTOR",
    "type": "RealList",
    "default": "1",
    "required": false,
    "unit": "NoUnit",
    "desc": "List of factors to be used to scale heat radiation time series in RADIATIONSERIES."
   },
   {
    "name": "SECTIONNUMBER",
    "type": "IntegerList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Section numbers in bundle definition where the variables will be plotted."
   },
   {
    "name": "SECTIONNUMBER",
    "type": "IntegerList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Section numbers in bundle definition where the variables will be plotted."
   },
   {
    "name": "SHAPE",
    "type": "Symbol",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Label of a shape that reside inside the BUNDLE. The SHAPE with the largest circumference is automatically the outer surface of BUNDLE."
   },
   {
    "name": "SIMULATION",
    "type": "Symbol",
    "default": "SIMPLIFIED",
    "required": true,
    "unit": "NoUnit",
    "desc": "If FULLIMPLICIT is used, all axially and time varying parameters are evaluated with a fully implicit time scheme. This will severely impact simulation speed. For a faster simulation, use SIMPLIFIED."
   },
   {
    "name": "SOILSURFACELEVEL",
    "type": "Real",
    "default": "0",
    "required": false,
    "unit": "m",
    "desc": "Vertical level that defines the surface of the soil."
   },
   {
    "name": "SOILTEMPERATURE",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "C",
    "desc": "Temperature at SOILTEMPLEVEL (or lowest vertical position of cross section.)"
   },
   {
    "name": "SOILTEMPLEVEL",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "Vertical level where the soil temperature is given. If this key is not used, the lowest vertical position of the cross section is used."
   },
   {
    "name": "SOILTEMPSERIES",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "C",
    "desc": "List of reference to TIMESERIES keywords. The value of each time series is scaled with a corresponding factor in SOILTEMPSERIESFACTOR and added as a temperature increment to the temperature defined in SOILTEMPERATURE."
   },
   {
    "name": "SOILTEMPSERIESFACTOR",
    "type": "RealList",
    "default": "1",
    "required": false,
    "unit": "NoUnit",
    "desc": "List of factors to be used to scale soil temperature time series in SOILTEMPSERIES."
   },
   {
    "name": "SOILVERTBOUND",
    "type": "Symbol",
    "default": "NOFLUX",
    "required": true,
    "unit": "NoUnit",
    "desc": "Ambient conditions for boundaries between SOILSURFACELEVEL and SOILTEMPLEVEL. When NOFLUX is used, there is no heat flow across external boundaries. For FIXEDTEMP, the temperature is determined by SOILTEMPERATURE. FIXEDTEMP is always used for boundaries at or below SOILTEMPLEVEL."
   },
   {
    "name": "TAMBIENT",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "C",
    "desc": "Ambient temperature. Input can either be a single value (constant along bundle length) or given explicitly for each section."
   },
   {
    "name": "TAMBIENTSERIES",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "C",
    "desc": "List of reference to TIMESERIES keywords. The value of each time series is scaled with a corresponding factor in TAMBSERIESFACTOR and added as an increment to the temperature defined in TAMBIENT or INTAMBIENT/OUTTAMBIENT."
   },
   {
    "name": "TAMBIENTTABLE",
    "type": "Symbol",
    "default": "",
    "required": false,
    "unit": "C",
    "desc": "Table with ambient temperatures. Type of table determines the INTERPOLATION used assigning values. If position is outside XVALUE in table, the temperature is held constant."
   },
   {
    "name": "TAMBSERIESFACTOR",
    "type": "RealList",
    "default": "1",
    "required": false,
    "unit": "NoUnit",
    "desc": "List of factors to be used to scale ambient temperature time series in TAMBIENTSERIES. Note that this key also introduces the unit of the function."
   },
   {
    "name": "TO",
    "type": "Symbol",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Label of the POSITION on the FLOWPATH where it exits the BUNDLE."
   },
   {
    "name": "TYPE",
    "type": "Symbol",
    "default": "VERTICALPOINTS",
    "required": true,
    "unit": "NoUnit",
    "desc": "Type of ambient data input. If TYPE = VERTICALPOINTS, ambient heat transfer coefficient, ambient temperature, radiation and emissivity will be linearly interpolated in the vertical axis between AMBIENTDATA definitions. For TYPE = SIMPLEBURIED, only a single AMBIENTDATA can be defined but different a"
   },
   {
    "name": "VARIABLE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "ValueUnitPair",
    "desc": "List of variables to be printed. Units may be specified."
   },
   {
    "name": "VARIABLE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "ValueUnitPair",
    "desc": "List of variables to be printed. Units may be specified."
   },
   {
    "name": "VARIABLE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "ValueUnitPair",
    "desc": "List of variables to be printed. Units may be specified."
   },
   {
    "name": "VELOCITY",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "m/s",
    "desc": "Speed of ambient fluid. If HOUTEROPTION is AIR, default is 4 m/s. If HOUTEROPTION is WATER, default is 1 m/s. Input can either be a single value (constant along bundle length), two values (length-interpolated) or given explicitly for each section."
   },
   {
    "name": "VERTPOS",
    "type": "Real",
    "default": "0",
    "required": false,
    "unit": "m",
    "desc": "Vertical position of given ambient conditions."
   },
   {
    "name": "VISCOSITY",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "N-s/m2",
    "desc": "Viscosity of ambient fluid. If HOUTEROPTION is AIR, 1.78E-5 N-s/m2 is used. If HOUTEROPTION is WATER, 1.40E-3 N-s/m2 is used. Input can either be a single value (constant along bundle length), two values (length-interpolated) or given explicitly for each section."
   },
   {
    "name": "XOFFSET",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "m",
    "desc": "The component's displacement along the x-axis relative to the center of the bundle."
   },
   {
    "name": "XPOS",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "List of X coordinates where the variables are plotted"
   },
   {
    "name": "XPOS",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "List of X coordinates where the variables are plotted"
   },
   {
    "name": "XPOS",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "List of X coordinates where the variables are plotted"
   },
   {
    "name": "YOFFSET",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "m",
    "desc": "The component's displacement along the y-axis relative to the center of the bundle."
   },
   {
    "name": "YPOS",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "List of Y coordinates where the variables are plotted"
   },
   {
    "name": "YPOS",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "List of Y coordinates where the variables are plotted"
   },
   {
    "name": "YPOS",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "m",
    "desc": "List of Y coordinates where the variables are plotted"
   }
  ]
 },
 "StandNode": {
  "olgaBlock": "StandNode",
  "cfBlock": null,
  "count": 12,
  "keywords": [
   {
    "name": "DRILLSTRING",
    "type": "Symbol",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "The reference to the flowpath of the drill string"
   },
   {
    "name": "DTPLOT",
    "type": "Real",
    "default": "0",
    "required": false,
    "unit": "s",
    "desc": "Interval for update of server data."
   },
   {
    "name": "DTPLOT",
    "type": "Real",
    "default": "0",
    "required": false,
    "unit": "s",
    "desc": "Interval for update of server data."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "OUTPUT",
    "type": "SymbolList",
    "default": "<None>",
    "required": true,
    "unit": "NoUnit",
    "desc": "Choose visibility for output variable. <None>: Output is only used internally for signal connections. OPC: The output will be visible on the OPC server (if SERVEROPTIONS is specified). FILE: Output is written to the trend plot file."
   },
   {
    "name": "TRANSMITTER",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Transmitter for which the variable is to be plotted."
   },
   {
    "name": "TRANSMITTER",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Transmitter for which the variable is to be plotted."
   },
   {
    "name": "VARIABLE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "ValueUnitPair",
    "desc": "List of variables to be printed. Units may be specified."
   },
   {
    "name": "VARIABLE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "ValueUnitPair",
    "desc": "List of variables to be printed. Units may be specified."
   },
   {
    "name": "VARIABLE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "ValueUnitPair",
    "desc": "List of variables to be printed. Units may be specified."
   },
   {
    "name": "VARIABLE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "ValueUnitPair",
    "desc": "List of variables to be printed. Units may be specified."
   }
  ]
 },
 "Submodel": {
  "olgaBlock": "Submodel",
  "cfBlock": "closure",
  "count": 94,
  "keywords": [
   {
    "name": "CASEFILE",
    "type": "String",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "For a LOCAL OLGA submodel: The case file defining the submodel to start up and connect to."
   },
   {
    "name": "CGG",
    "type": "String",
    "default": "CGGBOU",
    "required": false,
    "unit": "NoUnit",
    "desc": "Source tagname in the module representing the linked namespace item in the submodel. Gas phase mass flow for each component (output)."
   },
   {
    "name": "CGLTHL",
    "type": "String",
    "default": "CGLTHLBOU",
    "required": false,
    "unit": "NoUnit",
    "desc": "Source tagname in the module representing the linked namespace item in the submodel. Oil phase mass flow for each component (output)."
   },
   {
    "name": "CGLTWT",
    "type": "String",
    "default": "CGLTWTBOU",
    "required": false,
    "unit": "NoUnit",
    "desc": "Source tagname in the module representing the linked namespace item in the submodel. Water phase mass flow for each component (output)."
   },
   {
    "name": "CMG",
    "type": "String",
    "default": "CMG",
    "required": false,
    "unit": "NoUnit",
    "desc": "Source tagname in the module representing the linked namespace item in the submodel. Mass in gas phase for each component (output)."
   },
   {
    "name": "CMLTHL",
    "type": "String",
    "default": "CMLTHL",
    "required": false,
    "unit": "NoUnit",
    "desc": "Source tagname in the module representing the linked namespace item in the submodel. Mass in oil phase for each component (output)."
   },
   {
    "name": "CMLTWT",
    "type": "String",
    "default": "CMLTWT",
    "required": false,
    "unit": "NoUnit",
    "desc": "Source tagname in the module representing the linked namespace item in the submodel. Mass in water phase for each component (output)."
   },
   {
    "name": "COMPONENTS",
    "type": "String",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Source tagname for the item representing the list of components in the module."
   },
   {
    "name": "CONTROLLER",
    "type": "String",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Controller label"
   },
   {
    "name": "CPURATIO",
    "type": "Real",
    "default": "0",
    "required": false,
    "unit": "NoUnit",
    "desc": "The ratio of total CPU power to utilize for the submodel. This is only effective for OLGA submodels and with LOCATION set as INTERNAL or LOCAL. The value 1 means use all the available CPU power. The value  0 causes the CPU power to be evenly distributed among local OLGA submodels. If the sum of all "
   },
   {
    "name": "DEBUGOPTIONS",
    "type": "SymbolList",
    "default": "OFF",
    "required": false,
    "unit": "NoUnit",
    "desc": "Various debug options that can be set to help trace down a problem."
   },
   {
    "name": "DELETESNAP",
    "type": "String",
    "default": "DeleteSnap",
    "required": false,
    "unit": "NoUnit",
    "desc": "Source tagname for the item representing the delete snap command in the module."
   },
   {
    "name": "DELETESNAPENFORCEPAUSE",
    "type": "String",
    "default": "DeleteSnap.EnforcePause",
    "required": false,
    "unit": "NoUnit",
    "desc": "Source tagname for the item representing the delete snap enforcepause parameter in the module."
   },
   {
    "name": "DELETESNAPFILE",
    "type": "String",
    "default": "DeleteSnap.File",
    "required": false,
    "unit": "NoUnit",
    "desc": "Source tagname for the item representing the delete snap file parameter in the module."
   },
   {
    "name": "DGGDPB",
    "type": "String",
    "default": "DGGDP",
    "required": false,
    "unit": "NoUnit",
    "desc": "Source tagname in the module representing the linked namespace item in the submodel. Gas phase mass flow rate sensitivity with respect to pressure for each component (input)."
   },
   {
    "name": "DGGDPB",
    "type": "String",
    "default": "DGGDP",
    "required": false,
    "unit": "NoUnit",
    "desc": "Source tagname in the module representing the linked namespace item in the submodel. Gas phase mass flow rate sensitivity with respect to pressure for each component (input)."
   },
   {
    "name": "DGLTHLDPB",
    "type": "String",
    "default": "DGLTHLDP",
    "required": false,
    "unit": "NoUnit",
    "desc": "Source tagname in the module representing the linked namespace item in the submodel. Oil phase mass flow sensitivity with respect to pressure (input)."
   },
   {
    "name": "DGLTHLDPB",
    "type": "String",
    "default": "DGLTHLDP",
    "required": false,
    "unit": "NoUnit",
    "desc": "Source tagname in the module representing the linked namespace item in the submodel. Oil phase mass flow sensitivity with respect to pressure (input)."
   },
   {
    "name": "DGLTWTDPB",
    "type": "String",
    "default": "DGLTWTDP",
    "required": false,
    "unit": "NoUnit",
    "desc": "Source tagname in the module representing the linked namespace item in the submodel. Water phase mass flow sensitivity with respect to pressure (input)."
   },
   {
    "name": "DGLTWTDPB",
    "type": "String",
    "default": "DGLTWTDP",
    "required": false,
    "unit": "NoUnit",
    "desc": "Source tagname in the module representing the linked namespace item in the submodel. Water phase mass flow sensitivity with respect to pressure (input)."
   },
   {
    "name": "DPDGG",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "Pa-s/kg",
    "desc": "Pressure - gas mass flow differential"
   },
   {
    "name": "DPDGG",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "Pa-s/kg",
    "desc": "Pressure - gas mass flow differential"
   },
   {
    "name": "DPDGLTHL",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "Pa-s/kg",
    "desc": "Pressure - oil mass flow differential"
   },
   {
    "name": "DPDGLTHL",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "Pa-s/kg",
    "desc": "Pressure - oil mass flow differential"
   },
   {
    "name": "DPDGLTWT",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "Pa-s/kg",
    "desc": "Pressure - water mass flow differential"
   },
   {
    "name": "DPDGLTWT",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "Pa-s/kg",
    "desc": "Pressure - water mass flow differential"
   },
   {
    "name": "ENABLED",
    "type": "Symbol",
    "default": "ON",
    "required": true,
    "unit": "NoUnit",
    "desc": "If set to ON, the OLGA engine uses a scheduler for controlling attached submodels. If set to OFF, the scheduler is still present, but it will not be active."
   },
   {
    "name": "EXTERNALCLOCK",
    "type": "String",
    "default": "ExternalClock",
    "required": false,
    "unit": "NoUnit",
    "desc": "Source tagname for the item representing the external clock in the module."
   },
   {
    "name": "GASCMASS",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "kg/m3",
    "desc": "Normalized gas masses for each component (volumefractions multiplied by density)"
   },
   {
    "name": "GASCMASSFLOW",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "kg/s",
    "desc": "Gas mass flow rate. For compositional tracking its the flow rate of the gas phase for each component."
   },
   {
    "name": "HT",
    "type": "String",
    "default": "HT",
    "required": true,
    "unit": "NoUnit",
    "desc": "Name of time step variable to be transmitted. Note: if the unit is not specified, SI units will be used."
   },
   {
    "name": "HT",
    "type": "String",
    "default": "HT",
    "required": true,
    "unit": "NoUnit",
    "desc": "Name of time step variable to be transmitted. Note: if the unit is not specified, SI units will be used."
   },
   {
    "name": "HT",
    "type": "String",
    "default": "HT",
    "required": true,
    "unit": "NoUnit",
    "desc": "Name of time step variable to be transmitted. Note: if the unit is not specified, SI units will be used."
   },
   {
    "name": "HTEXT",
    "type": "Real",
    "default": "-1",
    "required": false,
    "unit": "s",
    "desc": "External time step limitation. If HTEXT is less than or equal to zero, external timestep limitation is disabled."
   },
   {
    "name": "HTEXT",
    "type": "Real",
    "default": "-1",
    "required": false,
    "unit": "s",
    "desc": "External time step limitation. If HTEXT is less than or equal to zero, external timestep limitation is disabled."
   },
   {
    "name": "HTEXT",
    "type": "Real",
    "default": "-1",
    "required": false,
    "unit": "s",
    "desc": "External time step limitation. If HTEXT is less than or equal to zero, external timestep limitation is disabled."
   },
   {
    "name": "INFO",
    "type": "String",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "General information about the case."
   },
   {
    "name": "INITTIME",
    "type": "String",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Initital time offset for simulation. The string must be formatted as \"YYYY-MM-DD hh:mm:ss\"."
   },
   {
    "name": "INPKEY",
    "type": "String",
    "default": "SETPOINT",
    "required": true,
    "unit": "NoUnit",
    "desc": "Source tagname in the module representing the linked namespace item in the submodel. Extern input variable used in submodel signal connection (input)."
   },
   {
    "name": "INTERPOLATION",
    "type": "Symbol",
    "default": "SECTIONWISE",
    "required": true,
    "unit": "NoUnit",
    "desc": "Type of interpolation used to calculate the ambient temperature and outer heat transfer coefficient. Note that the INTERPOLATION key is not used in TAMBIENTTABLE and HAMBIENTTABLE, as the interpolation is given by the type of table. Also outer heat transfer coefficient is only affected by the INTERP"
   },
   {
    "name": "INTERPOLATION",
    "type": "Symbol",
    "default": "SECTIONWISE",
    "required": true,
    "unit": "NoUnit",
    "desc": "Type of interpolation used to calculate the ambient temperature and outer heat transfer coefficient. Note that the INTERPOLATION key is not used in TAMBIENTTABLE and HAMBIENTTABLE, as the interpolation is given by the type of table. Also outer heat transfer coefficient is only affected by the INTERP"
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "LASTMESSAGE",
    "type": "String",
    "default": "LastMessage",
    "required": false,
    "unit": "NoUnit",
    "desc": "Source tagname for the item representing the last message in the module."
   },
   {
    "name": "LOADSNAP",
    "type": "String",
    "default": "LoadSnap",
    "required": false,
    "unit": "NoUnit",
    "desc": "Source tagname for the item representing the load snap command in the module."
   },
   {
    "name": "LOADSNAPENFORCEPAUSE",
    "type": "String",
    "default": "LoadSnap.EnforcePause",
    "required": false,
    "unit": "NoUnit",
    "desc": "Source tagname for the item representing the load snap enforcepause parameter in the module."
   },
   {
    "name": "LOADSNAPFILE",
    "type": "String",
    "default": "LoadSnap.File",
    "required": false,
    "unit": "NoUnit",
    "desc": "Source tagname for the item representing the load snap file parameter in the module."
   },
   {
    "name": "LOCATION",
    "type": "Symbol",
    "default": "MIDDLE",
    "required": true,
    "unit": "NoUnit",
    "desc": "Location in the wellbore section. MIDDLE if the reservoir pressure at the middle of the section is specified. BOTTOM if the reservoir pressure given is at the bottom of the section."
   },
   {
    "name": "MANUALCONTROLLER",
    "type": "String",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Label of the manual controller. The setpoint of the manual controller is modified"
   },
   {
    "name": "MAXSPEED",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "rpm",
    "desc": "Maximum pump speed."
   },
   {
    "name": "NCLOCKS",
    "type": "String",
    "default": "NCLOCKS",
    "required": false,
    "unit": "NoUnit",
    "desc": "Source tagname for the item representing the number of (external) clock updates received"
   },
   {
    "name": "NODE",
    "type": "String",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Node object in OLGA model where the FLOWOUT appears in the OLGA pipeline network."
   },
   {
    "name": "NSYNCHOPS",
    "type": "String",
    "default": "NSynchOps",
    "required": false,
    "unit": "NoUnit",
    "desc": "Source tagname for the item representing the number of time discontinuities detected"
   },
   {
    "name": "OILCMASS",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "kg/m3",
    "desc": "Normalized oil masses for each component (volumefractions multiplied by density)"
   },
   {
    "name": "OILCMASSFLOW",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "kg/s",
    "desc": "Oil mass flow rate. For compositional tracking its the flow rate of the oil phase for each component."
   },
   {
    "name": "PAUSE",
    "type": "Symbol",
    "default": "OFF",
    "required": true,
    "unit": "NoUnit",
    "desc": "Pause simulation when set to ON, 1 or TRUE. Continue simulation when set to OFF, 0 or FALSE"
   },
   {
    "name": "PRESSURE",
    "type": "Symbol",
    "default": "OFF",
    "required": true,
    "unit": "NoUnit",
    "desc": "Time-step control based on the second-order derivative of pressure w.r.t. time."
   },
   {
    "name": "PRESSURE",
    "type": "Symbol",
    "default": "OFF",
    "required": true,
    "unit": "NoUnit",
    "desc": "Time-step control based on the second-order derivative of pressure w.r.t. time."
   },
   {
    "name": "PT",
    "type": "String",
    "default": "PT",
    "required": false,
    "unit": "NoUnit",
    "desc": "Source tagname in the module representing the linked namespace item in the submodel. Pressure (output)."
   },
   {
    "name": "PT",
    "type": "String",
    "default": "PT",
    "required": false,
    "unit": "NoUnit",
    "desc": "Source tagname in the module representing the linked namespace item in the submodel. Pressure (output)."
   },
   {
    "name": "SAVESNAP",
    "type": "String",
    "default": "SaveSnap",
    "required": false,
    "unit": "NoUnit",
    "desc": "Source tagname for the item representing the save snap command in the module."
   },
   {
    "name": "SAVESNAPENFORCEPAUSE",
    "type": "String",
    "default": "SaveSnap.EnforcePause",
    "required": false,
    "unit": "NoUnit",
    "desc": "Source tagname for the item representing the save snap enforcepause parameter in the module."
   },
   {
    "name": "SAVESNAPFILE",
    "type": "String",
    "default": "SaveSnap.File",
    "required": false,
    "unit": "NoUnit",
    "desc": "Source tagname for the item representing the save snap file parameter in the module."
   },
   {
    "name": "SCHEDULING",
    "type": "Symbol",
    "default": "ON",
    "required": false,
    "unit": "NoUnit",
    "desc": "States whether the submodel is time controlled by a scheduler or if it is a free-running, autonomous model."
   },
   {
    "name": "SETTIME",
    "type": "String",
    "default": "SetTime",
    "required": false,
    "unit": "NoUnit",
    "desc": "Source tagname for the item representing the set time command in the module."
   },
   {
    "name": "SETTIMEENFORCEPAUSE",
    "type": "String",
    "default": "SaveSnap.EnforcePause",
    "required": false,
    "unit": "NoUnit",
    "desc": "Source tagname for the item representing the set time enforcepause parameter in the module."
   },
   {
    "name": "SETTIMETIME",
    "type": "String",
    "default": "SetTime.Time",
    "required": false,
    "unit": "NoUnit",
    "desc": "Source tagname for the item representing the set time time parameter in the module."
   },
   {
    "name": "SIMTIME",
    "type": "String",
    "default": "SIMTIME",
    "required": false,
    "unit": "NoUnit",
    "desc": "Source tagname for the item representing the current simulation time (the OLGA SIMTIME output variable) in the module."
   },
   {
    "name": "SIMULATIONSPEED",
    "type": "Real",
    "default": "0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Simulation speed relative to real-time. Zero means simulate at highest possible speed. Any other positive number means that the simulator will slow down the simulation so it matches the factor given relative to real time."
   },
   {
    "name": "SOURCE",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Labels of specified sources where the criteria changes will be applied."
   },
   {
    "name": "SOURCETAG",
    "type": "String",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "The source tagname to map up in the submodel."
   },
   {
    "name": "STATE",
    "type": "String",
    "default": "State",
    "required": false,
    "unit": "NoUnit",
    "desc": "Source tagname for the item representing the state in the module."
   },
   {
    "name": "STOP",
    "type": "String",
    "default": "Stop",
    "required": false,
    "unit": "NoUnit",
    "desc": "Source tagname for the item representing the stop command in the module."
   },
   {
    "name": "SUBMODELFILE",
    "type": "String",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Previously generated submodel file containing information about an already configured namespace module that should be loaded into the namespace."
   },
   {
    "name": "TAGPREFIX",
    "type": "String",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Common prefix to all namespace tags for this module. (e.g. \"myserver.mymodule.\"). This name is prefixed to all referenced namespace tags in this network component."
   },
   {
    "name": "TEMPERATURE",
    "type": "Symbol",
    "default": "WALL",
    "required": true,
    "unit": "NoUnit",
    "desc": "Specify the desired temperature calculation option. OFF: No temperature calculation, initial values are used. ADIABATIC: No energy exchange with the walls. Adiabatic flow is assumed. UGIVEN: Total heat transfer coefficient for the pipe-wall is given. No wall temperatures are calculated. WALL: Heat t"
   },
   {
    "name": "TEMPERATURE",
    "type": "Symbol",
    "default": "WALL",
    "required": true,
    "unit": "NoUnit",
    "desc": "Specify the desired temperature calculation option. OFF: No temperature calculation, initial values are used. ADIABATIC: No energy exchange with the walls. Adiabatic flow is assumed. UGIVEN: Total heat transfer coefficient for the pipe-wall is given. No wall temperatures are calculated. WALL: Heat t"
   },
   {
    "name": "TIME",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "s",
    "desc": "Time series for the SETPOINT key."
   },
   {
    "name": "TIMESTEP",
    "type": "String",
    "default": "HT",
    "required": false,
    "unit": "NoUnit",
    "desc": "Source tagname for the item representing the timestep (HT) in the module."
   },
   {
    "name": "TM",
    "type": "String",
    "default": "TM",
    "required": false,
    "unit": "NoUnit",
    "desc": "Source tagname in the module representing the linked namespace item in the submodel. Temperature (output)."
   },
   {
    "name": "TM",
    "type": "String",
    "default": "TM",
    "required": false,
    "unit": "NoUnit",
    "desc": "Source tagname in the module representing the linked namespace item in the submodel. Temperature (output)."
   },
   {
    "name": "TRANSMITTER",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Transmitter for which the variable is to be plotted."
   },
   {
    "name": "TYPE",
    "type": "Symbol",
    "default": "VERTICALPOINTS",
    "required": true,
    "unit": "NoUnit",
    "desc": "Type of ambient data input. If TYPE = VERTICALPOINTS, ambient heat transfer coefficient, ambient temperature, radiation and emissivity will be linearly interpolated in the vertical axis between AMBIENTDATA definitions. For TYPE = SIMPLEBURIED, only a single AMBIENTDATA can be defined but different a"
   },
   {
    "name": "TYPE",
    "type": "Symbol",
    "default": "VERTICALPOINTS",
    "required": true,
    "unit": "NoUnit",
    "desc": "Type of ambient data input. If TYPE = VERTICALPOINTS, ambient heat transfer coefficient, ambient temperature, radiation and emissivity will be linearly interpolated in the vertical axis between AMBIENTDATA definitions. For TYPE = SIMPLEBURIED, only a single AMBIENTDATA can be defined but different a"
   },
   {
    "name": "TYPE",
    "type": "Symbol",
    "default": "VERTICALPOINTS",
    "required": true,
    "unit": "NoUnit",
    "desc": "Type of ambient data input. If TYPE = VERTICALPOINTS, ambient heat transfer coefficient, ambient temperature, radiation and emissivity will be linearly interpolated in the vertical axis between AMBIENTDATA definitions. For TYPE = SIMPLEBURIED, only a single AMBIENTDATA can be defined but different a"
   },
   {
    "name": "TYPE",
    "type": "Symbol",
    "default": "VERTICALPOINTS",
    "required": true,
    "unit": "NoUnit",
    "desc": "Type of ambient data input. If TYPE = VERTICALPOINTS, ambient heat transfer coefficient, ambient temperature, radiation and emissivity will be linearly interpolated in the vertical axis between AMBIENTDATA definitions. For TYPE = SIMPLEBURIED, only a single AMBIENTDATA can be defined but different a"
   },
   {
    "name": "VARIABLE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "ValueUnitPair",
    "desc": "List of variables to be printed. Units may be specified."
   },
   {
    "name": "VARIABLE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "ValueUnitPair",
    "desc": "List of variables to be printed. Units may be specified."
   },
   {
    "name": "WATERCMASS",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "kg/m3",
    "desc": "Normalized water masses for each component (volumefractions multiplied by density)"
   },
   {
    "name": "WATERCMASSFLOW",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "kg/s",
    "desc": "Water mass flow rate. For compositional tracking its the flow rate of the water phase for each component."
   }
  ]
 },
 "SwitchController": {
  "olgaBlock": "SwitchController",
  "cfBlock": null,
  "count": 18,
  "keywords": [
   {
    "name": "BIAS",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Initial output signal."
   },
   {
    "name": "CLOSINGTIME",
    "type": "Real",
    "default": "10.0",
    "required": false,
    "unit": "s",
    "desc": "Time required to change valve settings or compressor speed from maximum to minimum value."
   },
   {
    "name": "DTPLOT",
    "type": "Real",
    "default": "0",
    "required": false,
    "unit": "s",
    "desc": "Interval for update of server data."
   },
   {
    "name": "EXPOSE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "NoUnit",
    "desc": "States which keys should be made available as input variables on the OPC server."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "MANUALOUTPUT",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Manual output."
   },
   {
    "name": "MAXCHANGE",
    "type": "Real",
    "default": "0.2",
    "required": false,
    "unit": "NoUnit",
    "desc": "Analog controller: Maximum allowed change in controller output signal from one time-step to the next. This restriction is used by the time-step control. If the change in output exceeds this value, OLGA will go back to the previous point in time and integrate with a shorter time-step. Digital control"
   },
   {
    "name": "MAXSIGNAL",
    "type": "Real",
    "default": "1.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Maximum output signal."
   },
   {
    "name": "MINSIGNAL",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Minimum output signal."
   },
   {
    "name": "MODE",
    "type": "SymbolList",
    "default": "EXTERNALSETPOINT",
    "required": true,
    "unit": "NoUnit",
    "desc": "AUTOMATIC: The setpoint is defined on the controller. MANUAL: The controller output is given by key MANUALOUTPUT. EXTERNALSIGNAL: The controller output is given by the controller connected to the SIGNAL terminal. EXTERNALSETPOINT the setpoint is given by the controller connected to the SETPOINT term"
   },
   {
    "name": "OPENINGTIME",
    "type": "Real",
    "default": "10.0",
    "required": false,
    "unit": "s",
    "desc": "Time required to change valve settings or compressor speed from minimum to maximum value."
   },
   {
    "name": "SETPOINT",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Setpoint values."
   },
   {
    "name": "STROKETIME",
    "type": "Real",
    "default": "10.0",
    "required": false,
    "unit": "s",
    "desc": "Stroke or actuator time. Time required to change valve settings or compressor speed from minimum to maximum value and vice versa."
   },
   {
    "name": "TIME",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "s",
    "desc": "Time series for the SETPOINT key."
   },
   {
    "name": "TIMESTEPCONTROL",
    "type": "Symbol",
    "default": "ON",
    "required": true,
    "unit": "NoUnit",
    "desc": "If TIMESTEPCONTROL=OFF the time step control is bypassed. If STROKETIME is less than DTMIN the time step control is also bypassed."
   },
   {
    "name": "VARIABLE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "ValueUnitPair",
    "desc": "List of variables to be printed. Units may be specified."
   },
   {
    "name": "VARIABLE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "ValueUnitPair",
    "desc": "List of variables to be printed. Units may be specified."
   },
   {
    "name": "VARIABLE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "ValueUnitPair",
    "desc": "List of variables to be printed. Units may be specified."
   }
  ]
 },
 "TableController": {
  "olgaBlock": "TableController",
  "cfBlock": null,
  "count": 16,
  "keywords": [
   {
    "name": "BIAS",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Initial output signal."
   },
   {
    "name": "CLOSINGTIME",
    "type": "Real",
    "default": "10.0",
    "required": false,
    "unit": "s",
    "desc": "Time required to change valve settings or compressor speed from maximum to minimum value."
   },
   {
    "name": "DELAY",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "s",
    "desc": "Time from when the measured value is read to when it is used by the controller."
   },
   {
    "name": "DTPLOT",
    "type": "Real",
    "default": "0",
    "required": false,
    "unit": "s",
    "desc": "Interval for update of server data."
   },
   {
    "name": "EXPOSE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "NoUnit",
    "desc": "States which keys should be made available as input variables on the OPC server."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "MAXCHANGE",
    "type": "Real",
    "default": "0.2",
    "required": false,
    "unit": "NoUnit",
    "desc": "Analog controller: Maximum allowed change in controller output signal from one time-step to the next. This restriction is used by the time-step control. If the change in output exceeds this value, OLGA will go back to the previous point in time and integrate with a shorter time-step. Digital control"
   },
   {
    "name": "MAXSIGNAL",
    "type": "Real",
    "default": "1.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Maximum output signal."
   },
   {
    "name": "MINSIGNAL",
    "type": "Real",
    "default": "0.0",
    "required": false,
    "unit": "NoUnit",
    "desc": "Minimum output signal."
   },
   {
    "name": "OPENINGTIME",
    "type": "Real",
    "default": "10.0",
    "required": false,
    "unit": "s",
    "desc": "Time required to change valve settings or compressor speed from minimum to maximum value."
   },
   {
    "name": "STROKETIME",
    "type": "Real",
    "default": "10.0",
    "required": false,
    "unit": "s",
    "desc": "Stroke or actuator time. Time required to change valve settings or compressor speed from minimum to maximum value and vice versa."
   },
   {
    "name": "TABLE",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Label of table for valve characteristics."
   },
   {
    "name": "TIMESTEPCONTROL",
    "type": "Symbol",
    "default": "ON",
    "required": true,
    "unit": "NoUnit",
    "desc": "If TIMESTEPCONTROL=OFF the time step control is bypassed. If STROKETIME is less than DTMIN the time step control is also bypassed."
   },
   {
    "name": "VARIABLE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "ValueUnitPair",
    "desc": "List of variables to be printed. Units may be specified."
   },
   {
    "name": "VARIABLE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "ValueUnitPair",
    "desc": "List of variables to be printed. Units may be specified."
   },
   {
    "name": "VARIABLE",
    "type": "SymbolList",
    "default": "",
    "required": true,
    "unit": "ValueUnitPair",
    "desc": "List of variables to be printed. Units may be specified."
   }
  ]
 },
 "UDGroup": {
  "olgaBlock": "UDGroup",
  "cfBlock": null,
  "count": 8,
  "keywords": [
   {
    "name": "DISPERSION",
    "type": "SymbolList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "User Defined (UD) dispersion names."
   },
   {
    "name": "INMASSFRACTION",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "-",
    "desc": "Mass fraction in layer, used for INITIALCONDITIONS. If not given, MASSFRACTION at start time will be used."
   },
   {
    "name": "LABEL",
    "type": "String",
    "default": "CONTR",
    "required": false,
    "unit": "NoUnit",
    "desc": "Identification label for this controller."
   },
   {
    "name": "LAYER",
    "type": "IntegerList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Wall layer numbers for plotting of wall temperatures. Layer no. 1 is the innermost one."
   },
   {
    "name": "MASSFRACTION",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "NoUnit",
    "desc": "Mass fractions of the components of the feed."
   },
   {
    "name": "OUTMASSFRACTION",
    "type": "Real",
    "default": "",
    "required": false,
    "unit": "-",
    "desc": "Mass fraction in layer, used for INITIALCONDITIONS. If not given, MASSFRACTION at start time will be used."
   },
   {
    "name": "PHASE",
    "type": "Symbol",
    "default": "THREE",
    "required": true,
    "unit": "NoUnit",
    "desc": "Define the number of phases to be simulated. In OLGA 6 the only option is THREE."
   },
   {
    "name": "TIME",
    "type": "RealList",
    "default": "",
    "required": false,
    "unit": "s",
    "desc": "Time series for the SETPOINT key."
   }
  ]
 }
};

/** 关键字 -> 出现它的 section 列表（同名关键字在 OLGA 里可跨 section 复用）。 */
export const KEYWORD_INDEX = (() => {
  const index = new Map();
  for (const [block, def] of Object.entries(OLGA_BLOCKS)) {
    for (const kw of def.keywords) {
      if (!index.has(kw.name)) index.set(kw.name, []);
      index.get(kw.name).push(block);
    }
  }
  return index;
})();

/** 关键字总条数（含跨 section 重复计次），给自检断言用。 */
export function keywordCount() {
  return Object.values(OLGA_BLOCKS).reduce((n, b) => n + b.keywords.length, 0);
}

/** 不重复关键字名个数。 */
export function uniqueKeywordCount() {
  return KEYWORD_INDEX.size;
}

/**
 * 关键字查询：返回该关键字在每个 section 里的定义（含厂商说明与默认值）。
 * 大小写不敏感；未知关键字返回空数组。
 */
export function lookup(word) {
  if (!word) return [];
  const key = String(word).trim().toUpperCase();
  const blocks = KEYWORD_INDEX.get(key);
  if (!blocks) return [];
  const out = [];
  for (const block of blocks) {
    const kw = OLGA_BLOCKS[block].keywords.find((k) => k.name === key);
    if (kw) out.push({ section: block, cfBlock: OLGA_BLOCKS[block].cfBlock, ...kw });
  }
  return out;
}

/** 前缀搜索（GUI 搜索框）；limit 默认 40 条。 */
export function search(prefix, limit = 40) {
  const p = String(prefix || '').trim().toUpperCase();
  if (!p) return [];
  const hits = [];
  for (const [name, blocks] of KEYWORD_INDEX) {
    if (name.startsWith(p)) hits.push({ name, sections: blocks.length });
  }
  hits.sort((a, b) => b.sections - a.sections || a.name.localeCompare(b.name));
  return hits.slice(0, limit);
}

/**
 * section 名子串搜索（增量 3 的 GUI 搜索框用）：`lookup` 只按关键字名精确
 * 命中，而「PID」这类查询命中的是 section 名 `PIDController`——控制器族
 * 没有同名关键字，只有同名 section。返回 [{section, cfBlock, count}]。
 */
export function sectionsMatching(query) {
  const q = String(query || '').trim().toUpperCase();
  if (!q) return [];
  return Object.entries(OLGA_BLOCKS)
    .filter(([name]) => name.toUpperCase().includes(q))
    .map(([name, def]) => ({ section: name, cfBlock: def.cfBlock, count: def.count }))
    .sort((a, b) => b.count - a.count || a.section.localeCompare(b.section));
}

/** 某 section 的必需关键字（required=true），生成最小 case 的骨架用。 */
export function requiredKeywords(section) {
  const def = OLGA_BLOCKS[section];
  if (!def) return [];
  // 同名关键字可带不同条件（如 EXPOSE/MODEL 在不同驱动下各一条），骨架里只保留一次
  return [...new Set(def.keywords.filter((k) => k.required).map((k) => k.name))];
}

/**
 * 对齐报告：把 OLGA 的 section 关键字集合与本仓库已知的字典键集合比。
 *
 * @param {Object<string, string[]>} cfKeys  形如 { pipes: ['length','diameter',...] }
 *        键是 ChuanFlow 块名，值是内核认的键；由调用方从 dictBlocks 注册表提取，
 *        本模块刻意不 import 它，避免数据层与视图层互相绑架。
 * @returns {{perBlock: Array, missing: Array, extra: Array}}
 *   perBlock: {olgaBlock, cfBlock, olgaKeys, cfKeys, matched, missing, extra, coverage}
 *   missing:  扁平 [{block, keyword}] —— OLGA 有、本仓库没有（可立项）
 *   extra:    扁平 [{block, keyword}] —— 本仓库有、OLGA 没有（自研扩展）
 */
export function alignReport(cfKeys = {}) {
  const perBlock = [];
  const missing = [];
  const extra = [];
  for (const [block, def] of Object.entries(OLGA_BLOCKS)) {
    if (!def.cfBlock) continue;
    const ours = new Set((cfKeys[def.cfBlock] || []).map((k) => String(k).toUpperCase()));
    const theirs = def.keywords.map((k) => k.name);
    const theirSet = new Set(theirs);
    const matched = theirs.filter((k) => ours.has(k));
    const miss = theirs.filter((k) => !ours.has(k));
    const ext = [...ours].filter((k) => !theirSet.has(k));
    perBlock.push({
      olgaBlock: block,
      cfBlock: def.cfBlock,
      // 去重后的 OLGA 关键字数：definition 条数（2228）里含跨驱动条件的重复，
      // 覆盖率必须按「不同键名」算，否则同一条 definition 被数两遍。
      // 「不同键名」数：名称先 toUpperCase 归一，否则 'NoUnit'/'s' 这类
      // 与 'NOUNIT'/'S' 会在大小写口径上各记一次，覆盖率分母就虚高
      olgaKeys: new Set(theirs.map((k) => k.toUpperCase())).size,
      olgaDefinitions: theirs.length,
      cfKeys: ours.size,
      matched: matched.length,
      missing: miss.length,
      extra: ext.length,
      // 覆盖率按「不同键名」算（与 olgaKeys 同分母），不是按 definition 条数；
      // matched/missing 是 definition 级明细，所以两者之和可能大于 olgaKeys
      coverage: theirs.length ? matched.length / theirs.length : 0,
    });
    for (const k of miss) missing.push({ block: def.cfBlock, keyword: k });
    for (const k of ext) extra.push({ block: def.cfBlock, keyword: k });
  }
  perBlock.sort((a, b) => b.olgaKeys - a.olgaKeys);
  return { perBlock, missing, extra };
}

/** OLGA 里没有被本仓库映射的 section（结构性缺口，按关键字数降序）。 */
export function unmappedSections() {
  return Object.entries(OLGA_BLOCKS)
    .filter(([, def]) => !def.cfBlock)
    .map(([block, def]) => ({ olgaBlock: block, keywords: def.count }))
    .sort((a, b) => b.keywords - a.keywords);
}
