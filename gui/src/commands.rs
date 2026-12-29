//! ChuanFlow M5 command layer.
//!
//! Everything here is plain Rust: the parsing helpers are pure functions and
//! are covered by `#[test]` without ever starting a WebView. The two
//! `#[tauri::command]` wrappers are thin enough that the tests exercise the
//! exact code path the GUI calls.

use std::collections::HashMap;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};
use std::sync::{Arc, Mutex};

use serde::{Deserialize, Serialize};

/// Monotonic id for temp files. Rust tests run in parallel threads within one
/// process, so `std::process::id()` alone would collide and clobber another
/// test's case script; this keeps every concurrent call's path unique.
static NEXT_TMP_ID: AtomicU64 = AtomicU64::new(0);
fn unique_tmp_id() -> u64 {
    NEXT_TMP_ID.fetch_add(1, Ordering::Relaxed)
}

// ---------------------------------------------------------------------------
// Case model + parser
// ---------------------------------------------------------------------------

#[derive(Debug, Clone, PartialEq, Default, Serialize, Deserialize)]
pub struct NodeDef {
    /// Node name, e.g. `A`.
    pub name: String,
    /// `Some(p)` for a fixed-pressure node, `None` for a free node.
    pub pressure: Option<f64>,
    /// Transient-only fields. Absent in steady cases; kept optional so a
    /// steady parse -> serialize round-trip stays byte-symmetric.
    pub volume: Option<f64>,
    pub bulk_modulus: Option<f64>,
    pub liquid_fraction: Option<f64>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct PipeDef {
    pub name: String,
    pub from: String,
    pub to: String,
    /// Pipe geometry, kept so drag-edited networks serialize into a case the
    /// C++ engine can actually run. Defaults match `network.cpp::loadNetwork`.
    pub length: f64,
    pub diameter: f64,
    pub roughness: f64,
    pub elevation: f64,
    /// Inline equipment the steadyNetwork kernel reads off the same pipe
    /// (`network.cpp::loadNetwork`): `valve` is the valve admittance K
    /// (0 = no valve) and the pump family is the affinity-law curve. 0 keys
    /// stay absent from the serialization so a plain pipe round-trips
    /// byte-identically.
    #[serde(default)]
    pub valve: f64,
    #[serde(default)]
    pub pump_head: f64,
    #[serde(default)]
    pub pump_rate: f64,
    #[serde(default)]
    pub pump_shutoff_head: f64,
    #[serde(default)]
    pub pump_stages: f64,
    #[serde(default)]
    pub pump_speed: f64,
    /// ESP advanced intake semantics (`network.cpp` reads both keys; the
    /// affinity-law pump is steady-network, transient rejects pumps).
    #[serde(default)]
    pub pump_gas_fraction: f64,
    #[serde(default)]
    pub pump_intake_pressure: f64,
    /// Gas-lift valve (§5.89): the dome pressure is the switch, the rest are
    /// its port/spring parameters. Steady-network element.
    #[serde(default)]
    pub lift_dome_pressure: f64,
    #[serde(default)]
    pub lift_area_ratio: f64,
    #[serde(default)]
    pub lift_spring_pressure: f64,
    #[serde(default)]
    pub lift_discharge_coeff: f64,
    #[serde(default)]
    pub lift_kappa: f64,
    /// Rod pump (§5.90): the barrel bore is the switch. Steady-network
    /// element (transient explicitly refuses it: no polished rod exists).
    #[serde(default)]
    pub rod_plunger_diameter: f64,
    #[serde(default)]
    pub rod_stroke_length: f64,
    #[serde(default)]
    pub rod_strokes_per_minute: f64,
    #[serde(default)]
    pub rod_diameter: f64,
    #[serde(default)]
    pub rod_length: f64,
    #[serde(default)]
    pub rod_young_modulus: f64,
    #[serde(default)]
    pub rod_density: f64,
    /// Per-pipe dict panel blocks (correlations + non-Newtonian rheology),
    /// §5.304: the panel writes them into the case text and the model must
    /// carry them through parse -> serialize, or the run-time dict loses the
    /// law and the kernel silently marches Beggs-Brill instead. Defaults
    /// match the kernel's "absent" values (empty word / -1 / 0), so a plain
    /// pipe round-trips byte-identically. The kernel still owns the scope
    /// rules (single-phase refusal, transient refusal, unknown words).
    #[serde(default)]
    pub correlation: String,
    #[serde(default)]
    pub flow_pattern: i64,
    #[serde(default)]
    pub flow_pattern_map: String,
    #[serde(default)]
    pub correlation_variant: i64,
    #[serde(default)]
    pub power_law_index: f64,
    #[serde(default)]
    pub consistency_index: f64,
    #[serde(default)]
    pub yield_stress: f64,
    /// HB 分支 Griffith 图版词键（network.cpp 读 true/false，仅可配
    /// correlation hagedornBrown）。§5.309: 与前端 hbGriffith 词键同轴，
    /// '' = 未设置，导出 dict 时空值保持缺席。
    #[serde(default)]
    pub hb_griffith: String,
}

impl Default for PipeDef {
    fn default() -> Self {
        Self {
            name: String::new(),
            correlation: String::new(),
            flow_pattern: -1,
            flow_pattern_map: String::new(),
            correlation_variant: 0,
            power_law_index: 0.0,
            consistency_index: 0.0,
            yield_stress: 0.0,
            hb_griffith: String::new(),
            from: String::new(),
            to: String::new(),
            length: 1000.0,
            diameter: 0.05,
            roughness: 0.0,
            elevation: 0.0,
            valve: 0.0,
            pump_head: 0.0,
            pump_rate: 0.0,
            pump_shutoff_head: 0.0,
            pump_stages: 0.0,
            pump_speed: 0.0,
            pump_gas_fraction: 0.0,
            pump_intake_pressure: 0.0,
            lift_dome_pressure: 0.0,
            lift_area_ratio: 0.0,
            lift_spring_pressure: 0.0,
            lift_discharge_coeff: 0.0,
            lift_kappa: 0.0,
            rod_plunger_diameter: 0.0,
            rod_stroke_length: 0.0,
            rod_strokes_per_minute: 0.0,
            rod_diameter: 0.0,
            rod_length: 0.0,
            rod_young_modulus: 0.0,
            rod_density: 0.0,
        }
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SourceDef {
    /// Dictionary entry name (the label before `{ ... }`).
    pub name: String,
    /// Node the source is attached to (the `node` key; may differ from name).
    pub node: String,
    /// Injection rate (m^3/s); negative means withdrawal.
    pub rate: f64,
}

/// §5.304b: the nested `fluid { blackoil { ... } }` block. The steadyNetwork
/// two-phase march reads exactly these keys (network.cpp black-oil PVT
/// layer); all six are optional in the dictionary, matching the kernel's
/// per-key defaults.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, Default)]
pub struct BlackoilDef {
    #[serde(default)]
    pub gas_gravity: Option<f64>,
    #[serde(default)]
    pub oil_density: Option<f64>,
    #[serde(default)]
    pub gor: Option<f64>,
    #[serde(default)]
    pub water_cut: Option<f64>,
    #[serde(default)]
    pub temperature: Option<f64>,
    #[serde(default)]
    pub surface_tension: Option<f64>,
}

/// The `fluid{}` block the steadyNetwork engine reads. Defaults match
/// `network.cpp::loadNetwork` so a model without an explicit block stays
/// byte-compatible with the M5 serializer.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct FluidDef {
    pub rho: f64,
    pub mu: f64,
    /// §5.304b: carried so a blackoil template survives the editor
    /// parse→serialize round trip (previously dropped → two-phase template
    /// ran as a single-phase network and the correlation guard misfired).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub blackoil: Option<BlackoilDef>,
}

impl Default for FluidDef {
    fn default() -> Self {
        Self { rho: 850.0, mu: 0.1, blackoil: None }
    }
}

#[derive(Debug, Clone, PartialEq, Default, Serialize, Deserialize)]
pub struct NetworkCase {
    pub nodes: Vec<NodeDef>,
    pub pipes: Vec<PipeDef>,
    pub sources: Vec<SourceDef>,
    #[serde(default)]
    pub fluid: FluidDef,
    /// Optional `time{}` block; present for transient cases, absent for steady.
    pub time: Option<TimeDef>,
}

/// Time controls kept so a transient case can be edited and serialized.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct TimeDef {
    pub dt: f64,
    pub end_time: f64,
    pub report_every: i64,
}

impl Default for TimeDef {
    fn default() -> Self {
        Self { dt: 0.01, end_time: 1.0, report_every: 1 }
    }
}

#[derive(Debug)]
struct Entry {
    name: String,
    kv: HashMap<String, String>,
}

fn strip_comment(line: &str) -> &str {
    let mut end = line.len();
    for (i, _) in line.char_indices() {
        let rest = &line[i..];
        if rest.starts_with("//") || rest.starts_with('#') {
            end = i;
            break;
        }
    }
    &line[..end]
}

/// §5.301e: fold newlines inside entry braces (brace depth ≥ 2) so multi-line
/// entries — a pipe whose statement list wraps onto the next line, legal dict
/// syntax the kernel accepts (e.g. tests/cases/steadyEquipmentValve) — parse
/// the same as single-line ones. Also merges a standalone `NAME` line with
/// its brace-only next line (`NAME\n{` → `NAME {`, e.g.
/// tests/cases/transientValve). Comments are stripped first so a `//`-tail
/// brace never skews the depth. Section-level (depth 1) newlines are kept:
/// the line-oriented scanner stays line-anchored.
fn fold_multiline_entries(text: &str) -> String {
    let joined = text.lines().map(strip_comment).collect::<Vec<_>>().join("\n");
    let mut out = String::with_capacity(joined.len());
    let mut depth: usize = 0;
    for ch in joined.chars() {
        match ch {
            '{' => {
                // `NAME\n{` → `NAME {`: a trailing identifier-only line owns
                // this brace (a section header or a named entry). Trailing
                // spaces/tabs on either side are tolerated.
                let trimmed = out.trim_end_matches([' ', '\t']);
                if trimmed.ends_with('\n') {
                    let head = trimmed.trim_end_matches('\n');
                    let last = head.rsplit([' ', '\t', '\n']).next().unwrap_or("");
                    let is_ident = !last.is_empty()
                        && (last.as_bytes()[0].is_ascii_alphabetic() || last.as_bytes()[0] == b'_')
                        && last.bytes().all(|b| b.is_ascii_alphanumeric() || b == b'_');
                    if is_ident {
                        out.truncate(head.len());
                        out.push(' ');
                    }
                }
                depth += 1;
                out.push(ch);
            }
            '}' => {
                depth = depth.saturating_sub(1);
                out.push(ch);
            }
            '\n' if depth > 1 => out.push(' '),
            _ => out.push(ch),
        }
    }
    out
}


fn section_kind(name: &str) -> &'static str {
    match name {
        "nodes" => "nodes",
        "pipes" => "pipes",
        "sources" => "sources",
        "time" => "time",
        "fluid" => "fluid",
        // solver/pvt/... are valid dictionary blocks we simply ignore.
        _ => "__skip__",
    }
}

/// Fold one `fluid{}` key/value set into the case's fluid block. Keys other
/// than rho/mu are ignored (the steadyNetwork loader reads exactly these).
fn update_fluid(fluid: &mut FluidDef, kv: &HashMap<String, String>) {
    if let Some(v) = kv.get("rho").and_then(|v| v.parse::<f64>().ok()) {
        fluid.rho = v;
    }
    if let Some(v) = kv.get("mu").and_then(|v| v.parse::<f64>().ok()) {
        fluid.mu = v;
    }
}

/// §5.304b: parse a `blackoil { key value; ... }` sub-body (already folded to
/// a single line by `fold_multiline_entries`) into a `BlackoilDef`. Unknown
/// keys are ignored; a body without any recognised key yields `None`.
fn blackoil_from_line(line: &str) -> Option<BlackoilDef> {
    let idx = line.find("blackoil")?;
    let open = line[idx..].find('{')? + idx;
    let close = line.rfind('}')?;
    if close < open {
        return None;
    }
    let kv = parse_kv_body(&line[open + 1..close]);
    let get = |k: &str| kv.get(k).and_then(|v| v.parse::<f64>().ok());
    let bo = BlackoilDef {
        gas_gravity: get("gasGravity"),
        oil_density: get("oilDensity"),
        gor: get("gor"),
        water_cut: get("waterCut"),
        temperature: get("temperature"),
        surface_tension: get("surfaceTension"),
    };
    if bo == BlackoilDef::default() {
        None
    } else {
        Some(bo)
    }
}

fn parse_entry(line: &str) -> Option<Entry> {
    let open = line.find('{')?;
    let close = line.rfind('}')?;
    if close < open {
        return None;
    }
    let name = line[..open].trim();
    if name.is_empty() || !name.chars().next()?.is_ascii_alphabetic() {
        return None;
    }
    if !name.chars().all(|c| c.is_ascii_alphanumeric() || c == '_') {
        return None;
    }

    let mut kv = HashMap::new();
    for stmt in line[open + 1..close].split(';') {
        let stmt = stmt.trim();
        if stmt.is_empty() {
            continue;
        }
        let mut it = stmt.splitn(2, char::is_whitespace);
        let key = it.next()?.trim();
        if key.is_empty() {
            continue;
        }
        let value = it.next().unwrap_or("").trim();
        kv.insert(key.to_string(), value.to_string());
    }
    Some(Entry { name: name.to_string(), kv })
}

/// Parse a simplified ChuanFlow dictionary (OpenFOAM style) into a `NetworkCase`.
///
/// Recognised blocks are `nodes`, `pipes` and `sources`; other blocks such as
/// `solver` / `fluid` are accepted but ignored. Entries are expected on a
/// single line, e.g. `A { pressure 3.0e4; }`. Comments (`//` and `#`) are
/// stripped. This is a pure function so it is cheap to unit-test and to call
/// from the GUI for live validation.
pub fn parse_case_text(text: &str) -> Result<NetworkCase, String> {
    let text_owned = fold_multiline_entries(text);
    let text = text_owned.as_str();
    let mut case = NetworkCase::default();
    let mut section: Option<String> = None;
    let mut pending: Option<String> = None;

    'lines: for (idx, raw) in text.lines().enumerate() {
        let line_no = idx + 1;
        let line = strip_comment(raw).trim();
        if line.is_empty() {
            continue;
        }

        if line == "}" {
            section = None;
            pending = None;
            continue;
        }
        if line == "{" {
            section = Some(pending.take().unwrap_or_else(|| "__skip__".to_string()));
            continue;
        }

        let tokens: Vec<&str> = line.split_whitespace().collect();
        let starts_with_ident = tokens.first().map(|t| is_identifier(t)).unwrap_or(false);

        // A bare identifier opens a block whose `{` sits on the next line.
        if tokens.len() == 1 && starts_with_ident {
            pending = Some(section_kind(tokens[0]).to_string());
            continue;
        }
        // `nodes {` on a single line.
        if tokens.len() == 2 && tokens[1] == "{" && starts_with_ident {
            section = Some(section_kind(tokens[0]).to_string());
            continue;
        }
        // Single-line `time { dt ...; endTime ...; }` and the same one-line
        // form of `fluid { rho ...; mu ...; }` — both have no named
        // sub-entries, so parse their whole body as key/value pairs.
        for flat in ["time", "fluid"] {
            if tokens.first().copied() == Some(flat)
                && line.contains('{')
                && line.contains('}')
            {
                let open = line.find('{').unwrap();
                let close = line.rfind('}').unwrap();
                let kv = parse_kv_body(&line[open + 1..close]);
                if flat == "time" {
                    update_time(&mut case.time, &kv);
                } else {
                    update_fluid(&mut case.fluid, &kv);
                    // §5.304b: nested `fluid { blackoil { ... } }` single line.
                    if line.contains("blackoil") {
                        case.fluid.blackoil = blackoil_from_line(line);
                    }
                }
                continue 'lines;
            }
        }

        let kind = section.clone();
        // Multi-line `time{}`/`fluid{}`: each line is a bare `key value;` pair.
        if matches!(kind.as_deref(), Some("time" | "fluid")) {
            let kv = parse_kv_body(line);
            if !kv.is_empty() {
                if kind.as_deref() == Some("time") {
                    update_time(&mut case.time, &kv);
                } else {
                    // §5.304b: a folded `blackoil { ... }` line inside the
                    // fluid section carries the sub-block on one line.
                    if line.contains("blackoil") {
                        case.fluid.blackoil = blackoil_from_line(line);
                    } else {
                        update_fluid(&mut case.fluid, &kv);
                    }
                }
            }
            continue;
        }
        if matches!(kind.as_deref(), Some("nodes" | "pipes" | "sources")) {
            let entry = parse_entry(line)
                .ok_or_else(|| format!("line {line_no}: cannot parse entry: {line}"))?;
            match kind.as_deref().unwrap() {
                "nodes" => {
                    let get = |k: &str| entry.kv.get(k).and_then(|v| v.parse::<f64>().ok());
                    case.nodes.push(NodeDef {
                        name: entry.name,
                        // §5.301f: a `fixedPressure` terminal maps onto the
                        // same pressure field (transientBlowdown's OUT node).
                        pressure: get("pressure").or_else(|| get("fixedPressure")),
                        volume: get("volume"),
                        bulk_modulus: get("bulkModulus"),
                        liquid_fraction: get("liquidFraction"),
                    });
                }
                "pipes" => {
                    let from = entry.kv.get("from").cloned().ok_or_else(|| {
                        format!("line {line_no}: pipe {} missing 'from'", entry.name)
                    })?;
                    let to = entry.kv.get("to").cloned().ok_or_else(|| {
                        format!("line {line_no}: pipe {} missing 'to'", entry.name)
                    })?;
                    let d = PipeDef::default();
                    let num = |k: &str, fallback: f64| {
                        entry.kv.get(k).and_then(|v| v.parse::<f64>().ok()).unwrap_or(fallback)
                    };
                    case.pipes.push(PipeDef {
                        name: entry.name,
                        from,
                        to,
                        length: num("length", d.length),
                        diameter: num("diameter", d.diameter),
                        roughness: num("roughness", d.roughness),
                        elevation: num("elevation", d.elevation),
                        valve: num("valve", 0.0),
                        pump_head: num("pumpHead", 0.0),
                        pump_rate: num("pumpRate", 0.0),
                        pump_shutoff_head: num("pumpShutoffHead", 0.0),
                        pump_stages: num("pumpStages", 0.0),
                        pump_speed: num("pumpSpeed", 0.0),
                        pump_gas_fraction: num("pumpGasFraction", 0.0),
                        pump_intake_pressure: num("pumpIntakePressure", 0.0),
                        lift_dome_pressure: num("liftDomePressure", 0.0),
                        lift_area_ratio: num("liftAreaRatio", 0.0),
                        lift_spring_pressure: num("liftSpringPressure", 0.0),
                        lift_discharge_coeff: num("liftDischargeCoeff", 0.0),
                        lift_kappa: num("liftKappa", 0.0),
                        rod_plunger_diameter: num("rodPlungerDiameter", 0.0),
                        rod_stroke_length: num("rodStrokeLength", 0.0),
                        rod_strokes_per_minute: num("rodStrokesPerMinute", 0.0),
                        rod_diameter: num("rodDiameter", 0.0),
                        rod_length: num("rodLength", 0.0),
                        rod_young_modulus: num("rodYoungModulus", 0.0),
                        rod_density: num("rodDensity", 0.0),
                        correlation: entry
                            .kv
                            .get("correlation")
                            .cloned()
                            .unwrap_or_default(),
                        flow_pattern: entry
                            .kv
                            .get("flowPattern")
                            .and_then(|v| v.parse::<i64>().ok())
                            .unwrap_or(-1),
                        flow_pattern_map: entry
                            .kv
                            .get("flowPatternMap")
                            .cloned()
                            .unwrap_or_default(),
                        correlation_variant: entry
                            .kv
                            .get("correlationVariant")
                            .and_then(|v| v.parse::<i64>().ok())
                            .unwrap_or(0),
                        power_law_index: num("flowIndex", 0.0),
                        consistency_index: num("consistency", 0.0),
                        yield_stress: num("yieldStress", 0.0),
                        hb_griffith: entry
                            .kv
                            .get("hbGriffith")
                            .map(|v| v.trim().to_string())
                            .unwrap_or_default(),
                    });
                }
                "sources" => {
                    let rate = entry
                        .kv
                        .get("rate")
                        .and_then(|v| v.parse::<f64>().ok())
                        .unwrap_or(0.0);
                    // Real cases: `well1 { node W1; rate ...; }`; the GUI's
                    // simplified form omits `node` and uses the entry name.
                    let node = entry.kv.get("node").cloned().unwrap_or_else(|| entry.name.clone());
                    case.sources.push(SourceDef { name: entry.name, node, rate });
                }
                _ => {}
            }
            continue;
        }

        // One-line block we do not care about, e.g. `solver { type steadyNetwork; }`.
        if line.contains('{') && line.contains('}') && starts_with_ident {
            continue;
        }
        if kind.as_deref() == Some("__skip__") {
            continue;
        }
        return Err(format!("line {line_no}: content outside of a block: {line}"));
    }

    if case.nodes.is_empty() && case.pipes.is_empty() && case.sources.is_empty() {
        return Err("empty case: no nodes, pipes or sources found".to_string());
    }
    for pipe in &case.pipes {
        if !case.nodes.iter().any(|n| n.name == pipe.from) {
            return Err(format!(
                "pipe {}: unknown from-node {}",
                pipe.name, pipe.from
            ));
        }
        if !case.nodes.iter().any(|n| n.name == pipe.to) {
            return Err(format!("pipe {}: unknown to-node {}", pipe.name, pipe.to));
        }
    }
    Ok(case)
}

fn is_identifier(s: &str) -> bool {
    let mut chars = s.chars();
    match chars.next() {
        Some(c) if c.is_ascii_alphabetic() => {}
        _ => return false,
    }
    chars.all(|c| c.is_ascii_alphanumeric() || c == '_')
}

/// Parse a bare `key value; key value;` body (no entry name) into a map. Used
/// for `time{}` which has no named sub-entries, unlike nodes/pipes/sources.
fn parse_kv_body(body: &str) -> HashMap<String, String> {
    let mut kv = HashMap::new();
    for stmt in body.split(';') {
        let stmt = stmt.trim();
        if stmt.is_empty() {
            continue;
        }
        let mut it = stmt.splitn(2, char::is_whitespace);
        let key = it.next().unwrap_or("").trim();
        let value = it.next().unwrap_or("").trim();
        if !key.is_empty() {
            kv.insert(key.to_string(), value.to_string());
        }
    }
    kv
}

/// Fold one `time{}` key/value set into the optional time block. Used by both
/// the single-line (`time { dt ...; }`) and multi-line forms.
fn update_time(time: &mut Option<TimeDef>, kv: &HashMap<String, String>) {
    let dt = kv.get("dt").and_then(|v| v.parse::<f64>().ok());
    let end = kv.get("endTime").and_then(|v| v.parse::<f64>().ok());
    if let (Some(dt), Some(end)) = (dt, end) {
        *time = Some(TimeDef {
            dt,
            end_time: end,
            report_every: kv
                .get("reportEvery")
                .and_then(|v| v.parse::<f64>().ok())
                .unwrap_or(1.0) as i64,
        });
    }
}

/// Format an `f64` the way the C++ `num()` helper does (`setprecision(12)`),
/// so a parse -> serialize -> parse round-trip keeps every value bit-identical.
#[allow(dead_code)] // used by serialize_network_case (round-trip authority + tests)
fn fmt_num(v: f64) -> String {
    let s = format!("{:.12}", v);
    let trimmed = s.trim_end_matches('0').trim_end_matches('.');
    if trimmed.is_empty() || trimmed == "-0" { "0".to_string() } else { trimmed.to_string() }
}

/// Serialize a `NetworkCase` back into a dictionary the C++ engine accepts.
///
/// This is the inverse of `parse_case_text`: every field the parser keeps is
/// written back (pipe geometry, source `node=` key, transient `time{}`), and
/// `parse_case_text(serialize_network_case(&c)) == c` holds for every case the
/// parser accepts. It is a pure function so round-trip correctness is cheap to
/// unit-test and the drag editor can call it before running the solver.
#[allow(dead_code)] // authority for the JS editor serializer; exercised by round-trip tests
pub fn serialize_network_case(case: &NetworkCase) -> String {
    let mut out = String::new();
    out.push_str("// generated by ChuanFlow GUI drag editor\n");
    out.push_str("solver { type steadyNetwork; }\n");
    // §5.304b: re-emit blackoil merged INTO the fluid block — Dictionary.cpp
    // lets a second same-named block shadow the first, so two `fluid{}`
    // blocks would drop rho from the (transient) loader's view.
    if let Some(bo) = &case.fluid.blackoil {
        let opt = |v: Option<f64>, k: &str| {
            v.map(|x| format!("{} {};", k, fmt_num(x))).unwrap_or_default()
        };
        out.push_str(&format!(
            "fluid {{ rho {}; mu {}; blackoil {{ {} {} {} {} {} {} }} }}\n\n",
            fmt_num(case.fluid.rho),
            fmt_num(case.fluid.mu),
            opt(bo.gas_gravity, "gasGravity"),
            opt(bo.oil_density, "oilDensity"),
            opt(bo.gor, "gor"),
            opt(bo.water_cut, "waterCut"),
            opt(bo.temperature, "temperature"),
            opt(bo.surface_tension, "surfaceTension"),
        ));
    } else {
        out.push_str(&format!(
            "fluid {{ rho {}; mu {}; }}\n\n",
            fmt_num(case.fluid.rho),
            fmt_num(case.fluid.mu)
        ));
    }

    out.push_str("nodes\n{\n");
    for n in &case.nodes {
        let mut fields = Vec::new();
        if let Some(p) = n.pressure {
            fields.push(format!("pressure {}", fmt_num(p)));
        }
        if let Some(v) = n.volume {
            fields.push(format!("volume {}", fmt_num(v)));
        }
        if let Some(b) = n.bulk_modulus {
            fields.push(format!("bulkModulus {}", fmt_num(b)));
        }
        if let Some(a) = n.liquid_fraction {
            fields.push(format!("liquidFraction {}", fmt_num(a)));
        }
        if fields.is_empty() {
            out.push_str(&format!("    {} {{}}\n", n.name));
        } else {
            out.push_str(&format!("    {} {{ {} }}\n", n.name, fields.join("; ") + ";"));
        }
    }
    out.push_str("}\n\npipes\n{\n");
    for p in &case.pipes {
        // inline equipment keys are emitted only when present (0 = absent),
        // so a plain pipe round-trips byte-identically through the parser
        let mut fields = format!(
            "from {}; to {}; length {}; diameter {}; roughness {}; elevation {};",
            p.from, p.to,
            fmt_num(p.length), fmt_num(p.diameter), fmt_num(p.roughness), fmt_num(p.elevation)
        );
        if p.valve != 0.0 {
            fields.push_str(&format!(" valve {};", fmt_num(p.valve)));
        }
        if p.pump_head != 0.0 {
            fields.push_str(&format!(" pumpHead {};", fmt_num(p.pump_head)));
        }
        if p.pump_rate != 0.0 {
            fields.push_str(&format!(" pumpRate {};", fmt_num(p.pump_rate)));
        }
        if p.pump_shutoff_head != 0.0 {
            fields.push_str(&format!(" pumpShutoffHead {};", fmt_num(p.pump_shutoff_head)));
        }
        if p.pump_stages != 0.0 {
            fields.push_str(&format!(" pumpStages {};", fmt_num(p.pump_stages)));
        }
        if p.pump_speed != 0.0 {
            fields.push_str(&format!(" pumpSpeed {};", fmt_num(p.pump_speed)));
        }
        if p.pump_gas_fraction != 0.0 {
            fields.push_str(&format!(" pumpGasFraction {};", fmt_num(p.pump_gas_fraction)));
        }
        if p.pump_intake_pressure != 0.0 {
            fields.push_str(&format!(" pumpIntakePressure {};", fmt_num(p.pump_intake_pressure)));
        }
        if p.lift_dome_pressure != 0.0 {
            fields.push_str(&format!(" liftDomePressure {};", fmt_num(p.lift_dome_pressure)));
        }
        if p.lift_area_ratio != 0.0 {
            fields.push_str(&format!(" liftAreaRatio {};", fmt_num(p.lift_area_ratio)));
        }
        if p.lift_spring_pressure != 0.0 {
            fields.push_str(&format!(" liftSpringPressure {};", fmt_num(p.lift_spring_pressure)));
        }
        if p.lift_discharge_coeff != 0.0 {
            fields.push_str(&format!(" liftDischargeCoeff {};", fmt_num(p.lift_discharge_coeff)));
        }
        if p.lift_kappa != 0.0 {
            fields.push_str(&format!(" liftKappa {};", fmt_num(p.lift_kappa)));
        }
        if p.rod_plunger_diameter != 0.0 {
            fields.push_str(&format!(" rodPlungerDiameter {};", fmt_num(p.rod_plunger_diameter)));
        }
        if p.rod_stroke_length != 0.0 {
            fields.push_str(&format!(" rodStrokeLength {};", fmt_num(p.rod_stroke_length)));
        }
        if p.rod_strokes_per_minute != 0.0 {
            fields.push_str(&format!(" rodStrokesPerMinute {};", fmt_num(p.rod_strokes_per_minute)));
        }
        if p.rod_diameter != 0.0 {
            fields.push_str(&format!(" rodDiameter {};", fmt_num(p.rod_diameter)));
        }
        if p.rod_length != 0.0 {
            fields.push_str(&format!(" rodLength {};", fmt_num(p.rod_length)));
        }
        if p.rod_young_modulus != 0.0 {
            fields.push_str(&format!(" rodYoungModulus {};", fmt_num(p.rod_young_modulus)));
        }
        if p.rod_density != 0.0 {
            fields.push_str(&format!(" rodDensity {};", fmt_num(p.rod_density)));
        }
        // §5.304: the per-pipe correlations/rheology panel blocks ride the
        // same model; empty/-1/0 stay absent so plain pipes keep round-tripping
        if !p.correlation.is_empty() {
            fields.push_str(&format!(" correlation {};", p.correlation));
        }
        if p.flow_pattern >= 0 {
            fields.push_str(&format!(" flowPattern {};", p.flow_pattern));
        }
        if !p.flow_pattern_map.is_empty() {
            fields.push_str(&format!(" flowPatternMap {};", p.flow_pattern_map));
        }
        if p.correlation_variant != 0 {
            fields.push_str(&format!(
                " correlationVariant {};",
                p.correlation_variant
            ));
        }
        if p.power_law_index != 0.0 {
            fields.push_str(&format!(" flowIndex {};", fmt_num(p.power_law_index)));
        }
        if p.consistency_index != 0.0 {
            fields.push_str(&format!(" consistency {};", fmt_num(p.consistency_index)));
        }
        if p.yield_stress != 0.0 {
            fields.push_str(&format!(" yieldStress {};", fmt_num(p.yield_stress)));
        }
        if !p.hb_griffith.is_empty() {
            fields.push_str(&format!(" hbGriffith {};", p.hb_griffith));
        }
        out.push_str(&format!("    {} {{ {} }}\n", p.name, fields));
    }
    out.push_str("}\n\nsources\n{\n");
    for s in &case.sources {
        // Always emit the explicit `node` key: real C++ loader reads it, and
        // the parser round-trips it regardless of whether it equals the name.
        out.push_str(&format!(
            "    {} {{ node {}; rate {}; }}\n",
            s.name, s.node, fmt_num(s.rate),
        ));
    }
    out.push_str("}\n");

    if let Some(t) = &case.time {
        out.push_str(&format!(
            "\ntime {{ dt {}; endTime {}; reportEvery {}; }}\n",
            fmt_num(t.dt), fmt_num(t.end_time), t.report_every,
        ));
    }
    out
}

// ---------------------------------------------------------------------------
// Solver output model + parser
// ---------------------------------------------------------------------------

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct NodeResult {
    pub name: String,
    pub pressure: f64,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct PipeResult {
    pub name: String,
    pub q: f64,
    pub v: f64,
    pub dp: f64,
    /// Liquid holdup α ([-]); `None` when the kernel pipe row carries no
    /// `HL` token (single-phase / valve / rod-pump branches), so a missing
    /// field reads as absent rather than a disguised zero.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub holdup: Option<f64>,
    /// Inlet flow-regime name as printed by the kernel (`segregated` /
    /// `transition` / `intermittent` / `distributed`); `None` when absent.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub regime: Option<String>,
    /// Outlet flow-regime name (`oRegime` token); `None` when absent.
    #[serde(default, skip_serializing_if = "Option::is_none", rename = "regimeOutlet")]
    pub regime_outlet: Option<String>,
    /// Outlet temperature (K, `T` token); `None` on every isothermal path,
    /// where the kernel prints no `T` token at all.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub temperature: Option<f64>,
}

#[derive(Debug, Clone, PartialEq, Default, Serialize, Deserialize)]
pub struct SolverSummary {
    pub nodes: Vec<NodeResult>,
    pub pipes: Vec<PipeResult>,
    pub iterations: u64,
    pub residual: f64,
    pub converged: bool,
}

// ---------------------------------------------------------------------------
// Transient output model + parser
// ---------------------------------------------------------------------------

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct TransientSample {
    pub t: f64,
    /// node name -> pressure (Pa)
    pub pressure: HashMap<String, f64>,
    /// node name -> liquid fraction alpha in [0,1]
    pub alpha: HashMap<String, f64>,
    /// node name -> hydrate fraction in [0,1]
    pub hydrate: HashMap<String, f64>,
    /// pipe name -> volumetric flow rate Q (m^3/s)
    pub flow: HashMap<String, f64>,
}

#[derive(Debug, Clone, PartialEq, Default, Serialize, Deserialize)]
pub struct TransientSeries {
    pub node_names: Vec<String>,
    pub pipe_names: Vec<String>,
    pub dt: f64,
    pub end_time: f64,
    pub steps: u64,
    pub samples: Vec<TransientSample>,
}

/// Parse the stdout of `chflow-1d-transient` into a time-ordered series.
///
/// The C++ `transientApp.cpp` emits one `t <value>` line followed by one
/// `node <name> p <p> alpha <a> hydrate <h>` per node and one
/// `pipe <name> Q <q>` per pipe, ending with `transient solved: steps=N`.
/// Tolerates the `[chflow] ` prefix and unknown lines; this is a pure function
/// so it is unit-testable without starting the engine.
pub fn parse_transient_output(out: &str) -> Result<TransientSeries, String> {
    let mut series = TransientSeries::default();
    let mut current: Option<TransientSample> = None;

    for raw in out.lines() {
        let line = raw.trim().trim_start_matches("[chflow]").trim();
        if line.is_empty() {
            continue;
        }

        if let Some(rest) = line.strip_prefix("transient:") {
            for tok in rest.split_whitespace() {
                if let Some(v) = tok.strip_prefix("dt=") {
                    series.dt = v.parse().unwrap_or(0.0);
                } else if let Some(v) = tok.strip_prefix("endTime=") {
                    series.end_time = v.parse().unwrap_or(0.0);
                }
            }
            continue;
        }

        if let Some(rest) = line.strip_prefix("t ") {
            if let Some(prev) = current.take() {
                series.samples.push(prev);
            }
            let t = rest
                .split_whitespace()
                .next()
                .and_then(|v| v.parse::<f64>().ok())
                .ok_or_else(|| format!("cannot parse time sample: {line}"))?;
            current = Some(TransientSample {
                t,
                pressure: HashMap::new(),
                alpha: HashMap::new(),
                hydrate: HashMap::new(),
                flow: HashMap::new(),
            });
            continue;
        }

        if let Some(rest) = line.strip_prefix("node ") {
            let parts: Vec<&str> = rest.split_whitespace().collect();
            // node <name> p <p> alpha <a> hydrate <h>  =  7 tokens
            if parts.len() >= 7 && parts[1] == "p" && parts[3] == "alpha" && parts[5] == "hydrate" {
                if let (Ok(p), Ok(a), Ok(h)) = (
                    parts[2].parse::<f64>(),
                    parts[4].parse::<f64>(),
                    parts[6].parse::<f64>(),
                ) {
                    if let Some(sample) = current.as_mut() {
                        let name = parts[0].to_string();
                        if !series.node_names.contains(&name) {
                            series.node_names.push(name.clone());
                        }
                        sample.pressure.insert(name.clone(), p);
                        sample.alpha.insert(name.clone(), a);
                        sample.hydrate.insert(name, h);
                    }
                }
            }
            continue;
        }

        if let Some(rest) = line.strip_prefix("pipe ") {
            let parts: Vec<&str> = rest.split_whitespace().collect();
            if parts.len() >= 3 && parts[1] == "Q" {
                if let Ok(q) = parts[2].parse::<f64>() {
                    if let Some(sample) = current.as_mut() {
                        let name = parts[0].to_string();
                        if !series.pipe_names.contains(&name) {
                            series.pipe_names.push(name.clone());
                        }
                        sample.flow.insert(name, q);
                    }
                }
            }
            continue;
        }

        if let Some(rest) = line.strip_prefix("transient solved:") {
            if let Some(s) = rest.split_whitespace().find(|t| t.starts_with("steps=")) {
                series.steps = s["steps=".len()..].parse().unwrap_or(0);
            }
        }
    }

    if let Some(prev) = current.take() {
        series.samples.push(prev);
    }
    if series.samples.is_empty() {
        return Err("no transient time samples found in solver output".to_string());
    }
    Ok(series)
}

fn value_after<'a>(s: &'a str, key: &str) -> Option<&'a str> {
    let pos = s.find(key)? + key.len();
    s[pos..].split_whitespace().next()
}

/// Parse the stdout of `chflow-1d-steady` into a structured summary.
///
/// Tolerates the `[chflow] ` log prefix and ignores lines it does not
/// understand, so extra fields on pipe rows (`Re`, `f`, `regime`, ...) are
/// harmless. Values are read as token/value pairs, which is exactly how the
/// C++ logger emits them (steadyNetworkApp.cpp).
pub fn parse_solver_output(out: &str) -> SolverSummary {
    let mut summary = SolverSummary::default();

    for raw in out.lines() {
        let line = raw.trim().trim_start_matches("[chflow]").trim();
        if line.is_empty() {
            continue;
        }

        if let Some(rest) = line.strip_prefix("node ") {
            let parts: Vec<&str> = rest.split_whitespace().collect();
            if parts.len() >= 3 && parts[1] == "p" {
                if let Ok(p) = parts[2].parse::<f64>() {
                    summary.nodes.push(NodeResult {
                        name: parts[0].to_string(),
                        pressure: p,
                    });
                }
            }
            continue;
        }

        if let Some(rest) = line.strip_prefix("pipe ") {
            let parts: Vec<&str> = rest.split_whitespace().collect();
            if parts.is_empty() {
                continue;
            }
            let name = parts[0].to_string();
            let mut q = 0.0f64;
            let mut v = 0.0f64;
            let mut dp = 0.0f64;
            let mut holdup: Option<f64> = None;
            let mut regime: Option<String> = None;
            let mut regime_outlet: Option<String> = None;
            let mut temperature: Option<f64> = None;
            // Scan every token rather than assuming a fixed layout: regime
            // flags and optional fields vary from case to case. HL/regime/
            // oRegime/T are the multiphase / thermal readout tokens the
            // kernel prints only when they apply; a missing token stays
            // `None` instead of being coerced to 0 / an empty regime.
            for i in 0..parts.len().saturating_sub(1) {
                match parts[i] {
                    "Q" => q = parts[i + 1].parse().unwrap_or(q),
                    "v" => v = parts[i + 1].parse().unwrap_or(v),
                    "dp" => dp = parts[i + 1].parse().unwrap_or(dp),
                    "HL" => holdup = parts[i + 1].parse().ok(),
                    "regime" => regime = Some(parts[i + 1].to_string()),
                    "oRegime" => regime_outlet = Some(parts[i + 1].to_string()),
                    "T" => temperature = parts[i + 1].parse().ok(),
                    _ => {}
                }
            }
            summary.pipes.push(PipeResult {
                name,
                q,
                v,
                dp,
                holdup,
                regime,
                regime_outlet,
                temperature,
            });
            continue;
        }

        if line.contains("steady solved:") {
            if let Some(it) = value_after(line, "iterations=").and_then(|s| s.parse::<u64>().ok()) {
                summary.iterations = it;
            }
            if let Some(r) = value_after(line, "residual=").and_then(|s| s.parse::<f64>().ok()) {
                summary.residual = r;
            }
            summary.converged = line.contains("(converged)");
        }
    }

    summary
}

// ---------------------------------------------------------------------------
// Solver job registry: start / poll / stop
// ---------------------------------------------------------------------------

/// One running (or finished) engine process. Output is accumulated by reader
/// threads so the UI can poll a tail without blocking the solver thread.
pub struct Job {
    /// Kept for the log / future registry introspection.
    #[allow(dead_code)]
    pub label: String,
    pub child: Arc<Mutex<std::process::Child>>,
    pub output: Arc<Mutex<String>>,
    pub finished: Arc<AtomicBool>,
    pub exit: Arc<Mutex<Option<i32>>>,
}

/// Tauri-managed registry of engine jobs keyed by a monotonic id.
#[derive(Default)]
pub struct JobRegistry {
    next: AtomicU64,
    jobs: Mutex<HashMap<u64, Job>>,
}

/// Append a chunk to the job's output. The buffer is APPEND-ONLY: the frontend
/// reconstructs the complete solve output by concatenating the incremental
/// deltas it polls, and parses the full series from that. Draining a bounded
/// tail here (the old behaviour) silently dropped the head of every long solve
/// and broke the frontend's byte-offset cursor, truncating its results.
fn append_output(buf: &Mutex<String>, chunk: &str) {
    let mut s = buf.lock().unwrap();
    s.push_str(chunk);
}

/// Spawn an engine job. The inner logic is Tauri-free so it is unit-testable.
pub fn spawn_job(
    registry: &JobRegistry,
    label: &str,
    exe_path: &str,
    case_path: &str,
) -> Result<u64, String> {
    let args = vec![case_path.to_string()];
    spawn_program(registry, label, exe_path, &args, case_path)
}

/// 5.673: spawn an arbitrary program line (used by the MPI entry: program is
/// `mpiexec`, args are `-np N <engine> <case>`). `case_path` only anchors the
/// working directory next to the case file.
pub fn spawn_program(
    registry: &JobRegistry,
    label: &str,
    program: &str,
    args: &[String],
    case_path: &str,
) -> Result<u64, String> {
    use std::process::{Command, Stdio};

    // Run the engine INSIDE the case file's directory. Several kernels write
    // their output with a RELATIVE name (`initial_vof_droplet.vtu`,
    // `out_poiseuille.vtu`, ...); a GUI launched from Finder/`open` inherits
    // cwd "/" which is not writable, so the vof family died on
    // "cannot open 'initial_vof_droplet.vtu' for writing". The case file is
    // written to a private temp dir, so anchoring here keeps those relative
    // outputs next to the run they belong to and always writable.
    let work_dir = std::path::Path::new(case_path)
        .parent()
        .map(|p| p.to_path_buf())
        .filter(|p| p.is_dir());

    let mut cmd = Command::new(program);
    cmd.args(args)
        .stdout(Stdio::piped())
        .stderr(Stdio::piped());
    if let Some(dir) = work_dir {
        cmd.current_dir(dir);
    }
    let mut child = cmd
        .spawn()
        .map_err(|e| format!("failed to spawn '{program}': {e}"))?;

    let out_buf: Arc<Mutex<String>> = Arc::new(Mutex::new(String::new()));
    let finished = Arc::new(AtomicBool::new(false));
    let exit: Arc<Mutex<Option<i32>>> = Arc::new(Mutex::new(None));

    let stdout = child
        .stdout
        .take()
        .ok_or_else(|| "child stdout unavailable".to_string())?;
    let stderr = child
        .stderr
        .take()
        .ok_or_else(|| "child stderr unavailable".to_string())?;

    let sink = out_buf.clone();
    std::thread::spawn(move || {
        use std::io::Read;
        let mut r = stdout;
        let mut chunk = [0u8; 4096];
        loop {
            match r.read(&mut chunk) {
                Ok(0) | Err(_) => break,
                Ok(n) => {
                    let text = String::from_utf8_lossy(&chunk[..n]);
                    append_output(&sink, &text);
                }
            }
        }
    });
    let sink = out_buf.clone();
    std::thread::spawn(move || {
        use std::io::Read;
        let mut r = stderr;
        let mut chunk = [0u8; 4096];
        loop {
            match r.read(&mut chunk) {
                Ok(0) | Err(_) => break,
                Ok(n) => {
                    let text = String::from_utf8_lossy(&chunk[..n]);
                    append_output(&sink, &text);
                }
            }
        }
    });

    let child_arc = Arc::new(Mutex::new(child));

    let finished2 = finished.clone();
    let exit2 = exit.clone();
    let wait_child = child_arc.clone();
    std::thread::spawn(move || {
        // wait() needs &mut Child: lock, wait, release before publishing the
        // exit code so stop_job can still lock during the wait.
        let code = {
            let mut c = wait_child.lock().unwrap();
            c.wait().map(|st| st.code().unwrap_or(-1)).unwrap_or(-1)
        };
        *exit2.lock().unwrap() = Some(code);
        finished2.store(true, Ordering::SeqCst);
    });

    let id = registry.next.fetch_add(1, Ordering::SeqCst);
    registry.jobs.lock().unwrap().insert(
        id,
        Job {
            label: label.to_string(),
            child: child_arc,
            output: out_buf,
            finished,
            exit,
        },
    );
    Ok(id)
}

/// One poll result: whether the job finished, its exit code (once finished),
/// the output delta since the caller's byte offset, and the new total byte
/// length to pass as the next offset.
#[derive(Serialize)]
pub struct JobStatus {
    pub finished: bool,
    pub exit: Option<i32>,
    pub output: String,
    pub total: usize,
}

/// Return the output written since byte offset `from` (the incremental delta),
/// plus the new total length. The buffer is append-only, so a cursor that starts
/// at 0 and advances by each delta reconstructs the complete output exactly --
/// no head is ever dropped, however long the solve runs.
fn poll_job_inner(registry: &JobRegistry, id: u64, from: usize) -> Option<JobStatus> {
    let jobs = registry.jobs.lock().unwrap();
    let job = jobs.get(&id)?;
    let finished = job.finished.load(Ordering::SeqCst);
    let (output, total) = {
        let s = job.output.lock().unwrap();
        // exact byte delta since the caller's cursor: every byte is delivered
        // once, in order. No line alignment here -- that would skip bytes and
        // lose data; the frontend's monitor buffers partial lines itself.
        let start = from.min(s.len());
        (s[start..].to_string(), s.len())
    };
    let exit = if finished {
        *job.exit.lock().unwrap()
    } else {
        None
    };
    Some(JobStatus { finished, exit, output, total })
}

fn stop_job_inner(registry: &JobRegistry, id: u64) -> Result<bool, String> {
    let jobs = registry.jobs.lock().unwrap();
    match jobs.get(&id) {
        Some(job) => {
            // Locking child's mutex: the waiter thread only waits, never
            // locks; kill is safe against the reader threads.
            let mut c = job.child.lock().unwrap();
            match c.kill() {
                Ok(()) => Ok(true),
                // already exited
                Err(_) => Ok(false),
            }
        }
        None => Err(format!("unknown job id {id}")),
    }
}

fn drop_job_inner(registry: &JobRegistry, id: u64) {
    registry.jobs.lock().unwrap().remove(&id);
}

/// Start an engine executable as a background job. Returns the job id the
/// frontend polls with `poll_job` and can terminate with `stop_job`.
#[tauri::command]
pub fn start_case(
    label: String,
    exe_path: String,
    case_path: String,
    state: tauri::State<JobRegistry>,
) -> Result<u64, String> {
    spawn_job(&state, &label, &exe_path, &case_path)
}

// ---------------------------------------------------------------------------
// 5.673: MPI parallel-run entry
// ---------------------------------------------------------------------------

/// The MPI-capable 3D binaries the GUI can launch under `mpiexec`. Every row
/// is a real CMake target built only when MPI was found (src/3d/apps), and
/// each reads the same single case.dict argument as its serial twin.
/// (frontend key, binary name, human label).
pub const MPI_ENGINES: &[(&str, &str, &str)] = &[
    ("mpiAmr", "chflow-3d-mpi-amr", "MPI 分布式 AMR（标记/负载迁移/分区聚合）"),
    ("mpiPiso", "chflow-3d-mpi-piso", "MPI PISO 瞬态单相"),
    ("mpiFlow", "chflow-3d-mpi-flow", "MPI flow 族并行求解"),
    ("mpiPhysics", "chflow-3d-mpi-physics", "MPI 多相物理族"),
    ("mpiNonConforming", "chflow-3d-mpi-nonconforming", "MPI 非共形界面"),
];

/// Rank ceiling honoured by the entry (the host's OpenMPI slot count is 6;
/// asking for more used to die in `mpiexec` with a slots error instead of a
/// message from this app).
pub const MPI_MAX_RANKS: u32 = 6;

/// Validate a requested rank count. 0 ranks or more than MPI_MAX_RANKS is
/// refused loudly; 1 is the serial reference run.
pub fn validate_mpi_ranks(np: u32) -> Result<u32, String> {
    if np == 0 {
        return Err("并行 rank 数必须 >= 1".to_string());
    }
    if np > MPI_MAX_RANKS {
        return Err(format!("并行 rank 数 {np} 超过上限 {MPI_MAX_RANKS}（本机 mpiexec slot 限制）"));
    }
    Ok(np)
}

/// Locate `mpiexec`: explicit env override, packaged Resources/bin, PATH,
/// common prefixes, then `$HOME/opt/*/bin/mpiexec` (dev OpenMPI installs).
pub fn resolve_mpiexec_with(
    env_override: Option<String>,
    packaged: Option<PathBuf>,
    path_var: Option<String>,
    extra_dirs: &[PathBuf],
) -> String {
    resolve_mpiexec_with_build(env_override, None, packaged, path_var, extra_dirs)
}

/// 5.673b: same as `resolve_mpiexec_with`, with an extra candidate between the
/// packaged launcher and PATH: the launcher the *engine build* recorded in the
/// repository's CMakeCache (`MPIEXEC_EXECUTABLE`). This host has BOTH MPICH
/// (mpich-4.2.3) and OpenMPI (openmpi-5.0.6); the engines are linked against
/// whichever CMake found (OpenMPI here). Launching an OpenMPI-linked rank under
/// MPICH's mpiexec does not fail cleanly — the ranks collapse to size 1 while
/// mpiexec reports success, so the "parallel" run silently becomes serial.
/// The dev app therefore prefers the build's own launcher.
pub fn resolve_mpiexec_with_build(
    env_override: Option<String>,
    build_launcher: Option<String>,
    packaged: Option<PathBuf>,
    path_var: Option<String>,
    extra_dirs: &[PathBuf],
) -> String {
    if let Some(p) = env_override {
        if !p.trim().is_empty() && Path::new(p.trim()).is_file() {
            return p.trim().to_string();
        }
    }
    if let Some(p) = packaged {
        if p.is_file() {
            return path_text(&p);
        }
    }
    if let Some(p) = build_launcher {
        if !p.trim().is_empty() && Path::new(p.trim()).is_file() {
            return p.trim().to_string();
        }
    }
    if let Some(path_var) = path_var {
        for dir in std::env::split_paths(&path_var) {
            for name in ["mpiexec", "mpirun"] {
                let cand = dir.join(name);
                if cand.is_file() {
                    return path_text(&cand);
                }
            }
        }
    }
    for dir in extra_dirs {
        for name in ["mpiexec", "mpirun"] {
            let cand = dir.join(name);
            if cand.is_file() {
                return path_text(&cand);
            }
        }
    }
    String::new()
}

fn mpiexec_extra_dirs() -> Vec<PathBuf> {
    let mut dirs: Vec<PathBuf> = [
        "/opt/homebrew/bin",
        "/usr/local/bin",
        "/opt/openmpi/bin",
        "/opt/local/bin",
    ]
    .iter()
    .map(PathBuf::from)
    .collect();
    if let Ok(home) = std::env::var("HOME") {
        let opt = Path::new(&home).join("opt");
        if let Ok(rd) = std::fs::read_dir(&opt) {
            let mut subs: Vec<PathBuf> = rd
                .filter_map(|e| e.ok())
                .map(|e| e.path().join("bin"))
                .collect();
            subs.sort();
            dirs.splice(0..0, subs);
        }
    }
    dirs
}

/// Read `MPIEXEC_EXECUTABLE` from a CMakeCache.txt (first `NAME:...=value` line).
pub fn parse_cmake_mpiexec(cache_text: &str) -> Option<String> {
    for line in cache_text.lines() {
        if let Some(rest) = line.strip_prefix("MPIEXEC_EXECUTABLE:") {
            if let Some((_, v)) = rest.split_once('=') {
                let v = v.trim();
                if !v.is_empty() {
                    return Some(v.to_string());
                }
            }
        }
    }
    None
}

/// The launcher of the engine build next to the GUI source tree (dev layout:
/// `<repo>/gui` + `<repo>/build/CMakeCache.txt`). Empty in a packaged install.
fn build_tree_mpiexec_launcher() -> Option<String> {
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).parent()?;
    for dir in ["build", "build2"] {
        let cache = root.join(dir).join("CMakeCache.txt");
        if let Ok(text) = std::fs::read_to_string(&cache) {
            if let Some(exe) = parse_cmake_mpiexec(&text) {
                if Path::new(&exe).is_file() {
                    return Some(exe);
                }
            }
        }
    }
    None
}

pub fn resolve_mpiexec() -> String {
    let packaged = std::env::current_exe().ok().and_then(|exe| {
        exe.ancestors()
            .find(|a| a.file_name().map(|n| n == "Contents").unwrap_or(false))
            .map(|c| c.join("Resources/bin").join("mpiexec"))
    });
    resolve_mpiexec_with_build(
        std::env::var("CHFLOW_MPIEXEC").ok(),
        build_tree_mpiexec_launcher(),
        packaged,
        std::env::var("PATH").ok(),
        &mpiexec_extra_dirs(),
    )
}

#[derive(Serialize)]
pub struct MpiEngineEntry {
    pub key: String,
    pub label: String,
    pub exe: String,
    pub exists: bool,
}

#[derive(Serialize)]
pub struct MpiStatus {
    pub mpiexec: String,
    pub maxRanks: u32,
    pub engines: Vec<MpiEngineEntry>,
}

/// Frontend hook: is `mpiexec` available, which MPI engines resolve (packaged
/// Resources/bin first, then the developer build tree), and the rank ceiling.
#[tauri::command]
pub fn mpi_status() -> MpiStatus {
    let mpiexec = resolve_mpiexec();
    let engines = MPI_ENGINES
        .iter()
        .map(|(key, bin, label)| {
            let exe = resolve_three_d_engine_named(bin);
            let exists = Path::new(&exe).is_file();
            MpiEngineEntry {
                key: (*key).to_string(),
                label: (*label).to_string(),
                exe,
                exists,
            }
        })
        .collect();
    MpiStatus {
        mpiexec,
        maxRanks: MPI_MAX_RANKS,
        engines,
    }
}

/// Start `<mpiexec> -np <np> <engine> <case>` as a stoppable background job
/// (poll_job / stop_job work unchanged). Refuses a missing mpiexec, a
/// non-file engine, and ranks outside 1..=MPI_MAX_RANKS.
#[tauri::command]
pub fn start_mpi_case(
    label: String,
    exe_path: String,
    case_path: String,
    np: u32,
    mpiexec: String,
    state: tauri::State<JobRegistry>,
) -> Result<u64, String> {
    let np = validate_mpi_ranks(np)?;
    let launcher = if mpiexec.trim().is_empty() {
        resolve_mpiexec()
    } else {
        mpiexec.trim().to_string()
    };
    if launcher.is_empty() || !Path::new(&launcher).is_file() {
        return Err("未找到 mpiexec：设置 CHFLOW_MPIEXEC 指向 MPI 启动器，或把 mpiexec 放进 PATH".to_string());
    }
    if !Path::new(&exe_path).is_file() {
        return Err(format!("MPI 内核不存在: {exe_path}"));
    }
    let args = vec![
        "-np".to_string(),
        np.to_string(),
        exe_path,
        case_path.clone(),
    ];
    spawn_program(&state, &label, &launcher, &args, &case_path)
}

/// Poll a job: the output delta since `offset` (bytes), the new total length,
/// finished flag and exit code (when done). A finished job is removed by this
/// call, so the final poll still carries the last delta before the drop.
#[tauri::command]
pub fn poll_job(id: u64, offset: usize, state: tauri::State<JobRegistry>) -> Result<JobStatus, String> {
    let status = poll_job_inner(&state, id, offset).ok_or_else(|| format!("unknown job id {id}"))?;
    if status.finished {
        drop_job_inner(&state, id);
    }
    Ok(status)
}

/// Terminate a running job (the stop button). Safe to call repeatedly.
#[tauri::command]
pub fn stop_job(id: u64, state: tauri::State<JobRegistry>) -> Result<bool, String> {
    let stopped = stop_job_inner(&state, id)?;
    if stopped {
        drop_job_inner(&state, id);
    }
    Ok(stopped)
}

// ---------------------------------------------------------------------------
// Project / artifact file IO
// ---------------------------------------------------------------------------

/// Read a UTF-8 text file (project JSON, .vtu field output, case dict).
#[tauri::command]
pub fn read_text_file(path: String) -> Result<String, String> {
    std::fs::read_to_string(&path).map_err(|e| format!("failed to read '{path}': {e}"))
}

/// List `.vtu` frames in a directory (sorted; the frontend applies natural
/// numeric ordering). A plain file path is accepted as a one-frame series.
#[tauri::command]
pub fn list_vtu_series(path: String) -> Result<Vec<String>, String> {
    let p = Path::new(&path);
    if p.is_file() {
        return Ok(vec![path_text(p)]);
    }
    let rd = std::fs::read_dir(p).map_err(|e| format!("failed to list '{path}': {e}"))?;
    let mut out = Vec::new();
    for ent in rd.flatten() {
        let ep = ent.path();
        if ep.is_file()
            && ep.extension()
                .and_then(|x| x.to_str())
                .map(|x| x.eq_ignore_ascii_case("vtu"))
                .unwrap_or(false)
        {
            out.push(path_text(&ep));
        }
    }
    out.sort();
    Ok(out)
}

/// Write a UTF-8 text file (project JSON, exported case dict).
#[tauri::command]
pub fn write_text_file(path: String, content: String) -> Result<(), String> {
    if let Some(parent) = Path::new(&path).parent() {
        if !parent.as_os_str().is_empty() {
            let _ = std::fs::create_dir_all(parent);
        }
    }
    std::fs::write(&path, content).map_err(|e| format!("failed to write '{path}': {e}"))
}

// ---------------------------------------------------------------------------
// Commands
// ---------------------------------------------------------------------------

/// Engine binary file name with the target OS executable suffix (empty on
/// macOS/Linux, ".exe" on Windows).
fn exe_file(name: &str) -> String {
    format!("{name}{}", std::env::consts::EXE_SUFFIX)
}

/// Stringify a resolved path for the frontend: always forward slashes so
/// `ends_with("<id>/case.dict")`-style checks and Command::spawn behave
/// identically on Windows (which accepts both separators).
fn path_text(p: &Path) -> String {
    p.to_string_lossy().replace('\\', "/")
}

/// Resolve the default engine executables for this installation.
///
/// A packaged .app carries the solvers in `Contents/Resources/bin/` and the
/// coupling template case in `Contents/Resources/cases/`; the lookup walks up
/// from the running binary (so it works wherever the .app lives, regardless
/// of the Finder-launched CWD being `/`) and falls back to the developer tree
/// relative to this source file. Pure path resolution - no processes are
/// spawned - so it is unit-testable.
pub fn resolve_default_engines() -> (String, String, String, String, String, String, String) {
    let steady_name = "chflow-1d-steady";
    let transient_name = "chflow-1d-transient";
    let coupled_name = "chflow-coupled-1d3d";
    let twofluid_name = "chflow-1d-twofluid";
    let nodal_name = "chflow-1d-nodal";
    let pvt_name = "chflow-pvt";
    let template_rel = "tests/cases/coupled1d3d/case.dict";

    // packaged layout: <...>/ChuanFlow GUI.app/Contents/MacOS/chflow-gui
    //              -> <...>/ChuanFlow GUI.app/Contents/Resources/bin/<exe>
    //              -> <...>/ChuanFlow GUI.app/Contents/Resources/cases/<case>
    let packaged: Option<(PathBuf, PathBuf, PathBuf, PathBuf, PathBuf, PathBuf, PathBuf)> =
        std::env::current_exe().ok().and_then(|exe| {
            for ancestor in exe.ancestors().skip(1) {
                // the Contents directory: its parent is the .app bundle
                if ancestor.file_name().map(|n| n == "Contents").unwrap_or(false) {
                    let bin = ancestor.join("Resources/bin");
                    let cases = ancestor.join("Resources/cases");
                    let steady = bin.join(exe_file(steady_name));
                    let transient = bin.join(exe_file(transient_name));
                    let coupled = bin.join(exe_file(coupled_name));
                    let twofluid = bin.join(exe_file(twofluid_name));
                    let nodal = bin.join(exe_file(nodal_name));
                    let pvt = bin.join(exe_file(pvt_name));
                    if steady.exists() && transient.exists() {
                        let template = if cases.join("coupled1d3d.dict").exists() {
                            cases.join("coupled1d3d.dict")
                        } else {
                            coupled.clone()
                        };
                        return Some((steady, transient, coupled, template, twofluid, nodal, pvt));
                    }
                    break;
                }
            }
            None
        });

    if let Some((steady, transient, coupled, template, twofluid, nodal, pvt)) = packaged {
        return (
            path_text(&steady),
            path_text(&transient),
            path_text(&coupled),
            path_text(&template),
            path_text(&twofluid),
            path_text(&nodal),
            path_text(&pvt),
        );
    }

    // developer tree: gui/src/commands.rs -> <root>/build/src/...
    let dev = Path::new(env!("CARGO_MANIFEST_DIR"))
        .parent()
        .unwrap()
        .join("build");
    (
        path_text(&dev.join("src/1d/apps").join(exe_file(steady_name))),
        path_text(&dev.join("src/1d/apps").join(exe_file(transient_name))),
        path_text(&dev.join("src/coupling/apps").join(exe_file(coupled_name))),
        path_text(&dev.parent().unwrap().join(template_rel)),
        path_text(&dev.join("src/1d/apps").join(exe_file(twofluid_name))),
        path_text(&dev.join("src/1d/apps").join(exe_file(nodal_name))),
        path_text(&dev.join("src/pvt/apps").join(exe_file(pvt_name))),
    )
}

/// E1 (§5.181): resolve a named 3D engine binary (packaged Resources/bin
/// first, developer tree second). The 3D family registry below keys every
/// member by its CMake target name.
pub fn resolve_three_d_engine_named(bin_name: &str) -> String {
    let packaged = std::env::current_exe().ok().and_then(|exe| {
        exe.ancestors()
            .find(|a| a.file_name().map(|n| n == "Contents").unwrap_or(false))
            .map(|c| c.join("Resources/bin").join(exe_file(bin_name)))
            .filter(|p| p.exists())
    });
    match packaged {
        Some(p) => path_text(&p),
        None => {
            let dev = Path::new(env!("CARGO_MANIFEST_DIR"))
                .parent()
                .unwrap()
                .join("build/src/3d/apps")
                .join(exe_file(bin_name));
            path_text(&dev)
        }
    }
}

/// E1: resolve the default 3D solver. piso-foam is the most general
/// pressure-based 3D app and the startedChannel template (a verified PISO
/// case) is verified against it.
pub fn resolve_default_3d_engine() -> String {
    resolve_three_d_engine_named("chflow-piso-foam")
}

/// E1 (§5.181): the 3D engine family registry. One row per 3D app that has a
/// real, engine-verified case (tests/cases/<case_id>/case.dict) AND honours
/// the `output { vtk ...; }` redirect the GUI's 3D flow injects, so the field
/// view can auto-load the VTU after the run. Members without a VTU-producing
/// path (cht, ale, adaptiveRefine, dynamicMesh, mixturePbm, qmom,
/// combustionDetailed) stay out of the GUI registry on purpose - wiring them
/// would promise a field view the app cannot deliver.
/// Rows: (frontend engine key, binary name, case id, human label).
pub const THREE_D_FAMILY: &[(&str, &str, &str, &str)] = &[
    ("threeD", "chflow-piso-foam", "startedChannel", "PISO 瞬态通道启动"),
    ("threeDSimple", "chflow-simple-foam", "poiseuilleChannel", "SIMPLE 稳态泊肃叶通道"),
    ("threeDVof", "chflow-vof", "vofDroplet", "VOF 液滴界面捕捉"),
    ("threeDCompressible", "chflow-3d-compressible", "compressibleNsSod", "可压缩 NS（Sod 激波管）"),
    ("threeDScalar", "chflow-scalar-transport", "advectionDiffusion", "标量对流-扩散"),
    ("threeDDpm", "chflow-3d-dpm", "dpmChannel", "DPM 颗粒通道（单向耦合）"),
    ("threeDP1", "chflow-3d-p1", "radiationP1Slab", "P1 辐射灰色介质板"),
    ("threeDCombustion", "chflow-3d-combustion", "combustionFixedOxidiser", "一步化学燃烧"),
    ("threeDLes", "chflow-3d-les", "lesSgs", "LES 亚格子模型"),
    ("threeDMelting", "chflow-3d-melting", "meltingFront", "熔化前沿（相变）"),
    ("threeDCavitation", "chflow-3d-cavitation", "cavitationVenturi", "Venturi 空化"),
    ("threeDEulerEuler", "chflow-3d-euler-euler", "3dEulerEulerPvt", "Euler-Euler 双流体（PVT 两相）"),
    ("threeDRsm", "chflow-3d-rsm", "rsmShear", "RSM 雷诺应力（LRR）"),
    ("threeDCht", "chflow-3d-cht", "chtTwoLayer", "CHT 共轭传热"),
    ("threeDSliding", "chflow-3d-sliding-mesh", "slidingMesh", "滑移网格"),
    ("threeDOverset", "chflow-3d-overset", "overset", "Overset 重叠网格"),
    ("threeDFsi", "chflow-3d-fsi", "fsi", "FSI 流固耦合"),
    ("threeDAle", "chflow-3d-ale", "aleTranslation", "ALE 动网格"),
];

/// One 3D family entry handed to the frontend: the persistent engine key,
/// the resolved binary path and the case template that drives it.
#[derive(Debug, Clone, Serialize)]
pub struct ThreeDEngineEntry {
    pub key: String,
    pub label: String,
    pub exe: String,
    pub case_id: String,
    pub case_path: String,
}

/// Resolve a CTest case dictionary: packaged Resources/cases/<id>.dict wins
/// when present, developer tree tests/cases/<id>/case.dict otherwise.
fn resolve_case_path(id: &str) -> PathBuf {
    let dev = Path::new(env!("CARGO_MANIFEST_DIR"))
        .parent()
        .unwrap()
        .join("tests/cases")
        .join(id)
        .join("case.dict");
    let packaged = std::env::current_exe().ok().and_then(|exe| {
        exe.ancestors()
            .find(|a| a.file_name().map(|n| n == "Contents").unwrap_or(false))
            .map(|contents| contents.join("Resources/cases").join(format!("{id}.dict")))
            .filter(|p| p.exists())
    });
    packaged.unwrap_or(dev)
}

/// E1 (§5.181): the full 3D family with resolved binary and case paths.
pub fn resolve_three_d_family() -> Vec<ThreeDEngineEntry> {
    THREE_D_FAMILY
        .iter()
        .map(|(key, bin, case_id, label)| ThreeDEngineEntry {
            key: (*key).to_string(),
            label: (*label).to_string(),
            exe: resolve_three_d_engine_named(bin),
            case_id: (*case_id).to_string(),
            case_path: path_text(&resolve_case_path(case_id)),
        })
        .collect()
}

/// Frontend hook: the 3D engine family (key / label / exe / case path).
#[tauri::command]
pub fn three_d_engines() -> Vec<ThreeDEngineEntry> {
    resolve_three_d_family()
}

/// E1 (§5.181): the 1D↔3D coupling engine family registry. Same row layout as
/// THREE_D_FAMILY: (frontend engine key, binary name, case id, human label).
/// The four members split along steady/transient × single-edge/multi-edge:
///   coupled               steady, one 3D block (the pre-existing default coupled)
///   coupledTransient      transient, one 3D block
///   coupledMulti          steady, several coupled edges on one shared run
///   coupledTransientMulti transient × multi-edge, per-edge inertance/shape terms
/// Every row pairs a coupled app with an engine-verified CTest case under
/// tests/cases/<case_id>/case.dict.
pub const COUPLED_FAMILY: &[(&str, &str, &str, &str)] = &[
    ("coupled", "chflow-coupled-1d3d", "coupled1d3d", "1D↔3D 稳态单边耦合（单 3D 块对接）"),
    ("coupledTransient", "chflow-coupled-1d3d-transient", "transientCoupled1d3d", "1D↔3D 瞬态单边耦合（时间步进单块）"),
    ("coupledMulti", "chflow-coupled-1d3d-multi", "coupled1d3dMulti", "1D↔3D 稳态多边耦合（多耦合边同台）"),
    ("coupledTransientMulti", "chflow-coupled-1d3d-transient-multi", "transientCoupledMulti1d3d", "1D↔3D 瞬态多边耦合（逐边惰性/形状项开关）"),
];

/// Resolve a named coupling engine binary (packaged Resources/bin first,
/// developer tree second) - the coupling twin of `resolve_three_d_engine_named`.
pub fn resolve_coupled_engine_named(bin_name: &str) -> String {
    let packaged = std::env::current_exe().ok().and_then(|exe| {
        exe.ancestors()
            .find(|a| a.file_name().map(|n| n == "Contents").unwrap_or(false))
            .map(|c| c.join("Resources/bin").join(exe_file(bin_name)))
            .filter(|p| p.exists())
    });
    match packaged {
        Some(p) => path_text(&p),
        None => {
            let dev = Path::new(env!("CARGO_MANIFEST_DIR"))
                .parent()
                .unwrap()
                .join("build/src/coupling/apps")
                .join(exe_file(bin_name));
            path_text(&dev)
        }
    }
}

/// E1 (§5.181): the full coupling family with resolved binary and case paths.
pub fn resolve_coupled_family() -> Vec<ThreeDEngineEntry> {
    COUPLED_FAMILY
        .iter()
        .map(|(key, bin, case_id, label)| ThreeDEngineEntry {
            key: (*key).to_string(),
            label: (*label).to_string(),
            exe: resolve_coupled_engine_named(bin),
            case_id: (*case_id).to_string(),
            case_path: path_text(&resolve_case_path(case_id)),
        })
        .collect()
}

/// Frontend hook: the coupling engine family (key / label / exe / case path).
#[tauri::command]
pub fn coupled_engines() -> Vec<ThreeDEngineEntry> {
    resolve_coupled_family()
}

/// 5.702 (GUI engine coverage): one row per built engine binary for the
/// generic "all engines" panel. Every `chflow-*` executable in the developer
/// build tree or the packaged Resources/bin gets a row; no binary is left
/// without a panel entry.
#[derive(Debug, Clone, Serialize, PartialEq)]
pub struct EngineBinaryEntry {
    pub bin: String,
    pub path: String,
    pub category: String,
    pub exists: bool,
}

fn engine_category(path: &Path) -> String {
    let txt = path.to_string_lossy().replace('\\', "/");
    for (needle, label) in [
        ("/3d/apps/", "3d"),
        ("/1d/apps/", "1d"),
        ("/coupling/apps/", "coupling"),
        ("/pvt/apps/", "pvt"),
        ("/Resources/bin/", "packaged"),
    ] {
        if txt.contains(needle) {
            return label.to_string();
        }
    }
    "other".to_string()
}

fn walk_engine_binaries(dir: &Path, out: &mut Vec<EngineBinaryEntry>) {
    let Ok(rd) = std::fs::read_dir(dir) else { return; };
    for entry in rd.flatten() {
        let path = entry.path();
        let name = entry.file_name().to_string_lossy().to_string();
        if path.is_dir() {
            if name == "CMakeFiles" || name.starts_with('.') {
                continue;
            }
            walk_engine_binaries(&path, out);
            continue;
        }
        if !name.starts_with("chflow-") {
            continue;
        }
        let lower = name.to_ascii_lowercase();
        if lower.ends_with(".so")
            || lower.ends_with(".dylib")
            || lower.ends_with(".a")
            || lower.ends_with(".o")
            || lower.ends_with(".d")
            || lower.ends_with(".pdb")
            || lower.ends_with(".ilk")
            || lower.ends_with(".exp")
            || lower.ends_with(".lib")
        {
            continue;
        }
        let bin = if lower.ends_with(".exe") {
            &name[..name.len() - 4]
        } else {
            name.as_str()
        };
        out.push(EngineBinaryEntry {
            bin: bin.to_string(),
            path: path.to_string_lossy().into_owned(),
            category: engine_category(&path),
            exists: path.exists(),
        });
    }
}

/// Collect engine binaries from one tree (roots are tried in the caller).
/// `pub(crate)` so the Rust unit test can feed a temporary tree without
/// depending on the developer build.
pub(crate) fn collect_engine_binaries(root: &Path) -> Vec<EngineBinaryEntry> {
    let mut out = Vec::new();
    walk_engine_binaries(root, &mut out);
    out.sort_by(|a, b| a.bin.cmp(&b.bin).then_with(|| a.path.cmp(&b.path)));
    out.dedup_by(|a, b| a.bin == b.bin);
    out
}

/// Frontend hook: every built engine binary with its category. Packaged
/// Resources/bin wins over the developer tree for the same binary name.
#[tauri::command]
pub fn all_engines() -> Vec<EngineBinaryEntry> {
    let mut rows: Vec<EngineBinaryEntry> = Vec::new();
    let packaged = std::env::current_exe().ok().and_then(|exe| {
        exe.ancestors()
            .find(|a| a.file_name().map(|n| n == "Contents").unwrap_or(false))
            .map(|c| c.join("Resources/bin"))
            .filter(|p| p.is_dir())
    });
    if let Some(p) = packaged {
        rows.extend(collect_engine_binaries(&p));
    }
    let dev = Path::new(env!("CARGO_MANIFEST_DIR"))
        .parent()
        .unwrap()
        .join("build/src");
    for e in collect_engine_binaries(&dev) {
        if !rows.iter().any(|r| r.bin == e.bin) {
            rows.push(e);
        }
    }
    rows.sort_by(|a, b| a.bin.cmp(&b.bin));
    rows
}

/// Generic engine runner for the all-engines panel: writes the supplied case
/// text to a unique temporary dict, runs ANY `chflow-*` binary, and returns
/// raw stdout/stderr without imposing the 1D-network parser (the 106 engines
/// read many different dictionary dialects). The binary must exist.
#[derive(Debug, Clone, Serialize)]
pub struct RawRunResult {
    pub ok: bool,
    pub exit_code: i32,
    pub stdout: String,
    pub stderr: String,
    pub elapsed_ms: u64,
}

#[tauri::command]
pub fn run_engine_text(case_text: String, exe_path: String) -> Result<RawRunResult, String> {
    if !Path::new(&exe_path).exists() {
        return Err(format!("engine binary does not exist: {exe_path}"));
    }
    let path = std::env::temp_dir().join(format!(
        "chflow_gui_engine_{}_{}.dict",
        std::process::id(),
        unique_tmp_id()));
    std::fs::write(&path, &case_text)
        .map_err(|e| format!("failed to write temporary case file: {e}"))?;
    let started = std::time::Instant::now();
    let output = std::process::Command::new(&exe_path)
        .arg(&path)
        .output();
    let elapsed_ms = started.elapsed().as_millis() as u64;
    let _ = std::fs::remove_file(&path);
    let output = output.map_err(|e| format!("failed to spawn '{exe_path}': {e}"))?;
    Ok(RawRunResult {
        ok: output.status.success(),
        exit_code: output.status.code().unwrap_or(-1),
        stdout: String::from_utf8_lossy(&output.stdout).into_owned(),
        stderr: String::from_utf8_lossy(&output.stderr).into_owned(),
        elapsed_ms,
    })
}

// ---------------------------------------------------------------------------
// §5.299 engine-path persistence guard (GUI 引擎路径持久化陷阱的收口)
//
// The frontend persists engine paths in localStorage and restores them
// unconditionally at startup. A path persisted from an old packaged .app can
// therefore silently outrun the freshly built developer-tree kernel ("源码是
// 新的、界面跑的是旧求解器"). The guard below re-validates every persisted
// path on the Rust side: a persisted path is kept only when it still exists
// AND is not older than the developer-tree baseline; anything else falls back
// to the backend resolve. Each entry also carries an origin label so the UI
// can show where the kernel actually comes from.
// ---------------------------------------------------------------------------

/// Where a kernel binary lives, as shown in the UI.
fn engine_origin_label(p: &Path) -> String {
    let text = path_text(p);
    if text.contains(".app/Contents/Resources") {
        "随包（.app Resources/bin）".to_string()
    } else if text.contains("/build/") {
        "开发树 build/".to_string()
    } else if text.contains("/tests/cases/") {
        "开发树测试用例".to_string()
    } else {
        "自定义路径".to_string()
    }
}

/// Developer-tree baseline path for one persisted engine key. This is the
/// freshly built kernel the persisted value must not be older than. Empty
/// when the key is unknown to the backend (the caller then trusts existence
/// alone, matching the pre-guard behaviour).
fn dev_baseline_for_key(key: &str) -> PathBuf {
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).parent().unwrap();
    let dev = root.join("build");
    let app = |sub: &str, bin: &str| dev.join(sub).join(exe_file(bin));
    match key {
        "steady" => app("src/1d/apps", "chflow-1d-steady"),
        "pointElements" => app("src/1d/apps", "chflow-1d-point-elements"),
        "transient" => app("src/1d/apps", "chflow-1d-transient"),
        "coupled" => app("src/coupling/apps", "chflow-coupled-1d3d"),
        "coupledCase" => root.join("tests/cases/coupled1d3d/case.dict"),
        "twofluid" => app("src/1d/apps", "chflow-1d-twofluid"),
        "nodal" => app("src/1d/apps", "chflow-1d-nodal"),
        "pvt" => app("src/pvt/apps", "chflow-pvt"),
        "threeD" => PathBuf::from(resolve_default_3d_engine()),
        k => {
            if let Some((_, bin, _, _)) = THREE_D_FAMILY.iter().find(|(key, _, _, _)| *key == k) {
                PathBuf::from(resolve_three_d_engine_named(bin))
            } else if let Some((_, bin, _, _)) = COUPLED_FAMILY.iter().find(|(key, _, _, _)| *key == k) {
                PathBuf::from(resolve_coupled_engine_named(bin))
            } else {
                PathBuf::new()
            }
        }
    }
}

fn fs_mtime(p: &Path) -> Option<std::time::SystemTime> {
    std::fs::metadata(p).and_then(|m| m.modified()).ok()
}

/// Decide one engine key: keep the persisted path only when it exists AND is
/// not older than the developer-tree baseline; otherwise fall back to the
/// backend resolve. Returns (final path, origin label, source tag).
/// Source tags: `resolved` (backend resolve), `persisted` (kept),
/// `fallback-missing` (persisted path gone), `fallback-stale` (older than dev).
pub fn check_engine_entry(key: &str, persisted: &str) -> (String, String, String) {
    let dev = dev_baseline_for_key(key);
    if persisted.is_empty() {
        return if dev.as_os_str().is_empty() {
            (String::new(), "未解析".to_string(), "resolved".to_string())
        } else {
            (path_text(&dev), engine_origin_label(&dev), "resolved".to_string())
        };
    }
    let pp = Path::new(persisted);
    if !pp.exists() {
        // persisted path gone -> backend resolve
        if dev.as_os_str().is_empty() {
            return (persisted.to_string(), engine_origin_label(pp), "persisted".to_string());
        }
        return (path_text(&dev), engine_origin_label(&dev), "fallback-missing".to_string());
    }
    // exists: stale only when a dev baseline exists and is newer
    let stale = match (fs_mtime(pp), fs_mtime(&dev)) {
        (Some(a), Some(b)) => a < b,
        _ => false,
    };
    if stale && !dev.as_os_str().is_empty() {
        (path_text(&dev), engine_origin_label(&dev), "fallback-stale".to_string())
    } else {
        (persisted.to_string(), engine_origin_label(pp), "persisted".to_string())
    }
}

/// One engine key handed back to the frontend after the persistence guard:
/// the path to use, where it comes from and whether the persisted value
/// survived or was replaced by the backend resolve.
#[derive(Debug, Clone, Serialize)]
pub struct EngineGuardEntry {
    pub key: String,
    pub path: String,
    pub origin: String,
    pub source: String,
}

/// §5.299: validate the frontend's persisted engine map. Keys absent from the
/// map (or unknown to the backend) resolve straight to the developer-tree
/// default, mirroring `default_engines`' second branch.
#[tauri::command]
pub fn resolve_engines_checked(
    persisted: std::collections::HashMap<String, String>,
) -> Vec<EngineGuardEntry> {
    let mut keys: Vec<String> = persisted.keys().cloned().collect();
    for known in [
        "steady",
        "pointElements",
        "transient",
        "coupled",
        "coupledCase",
        "twofluid",
        "nodal",
        "pvt",
        "threeD",
    ] {
        if !keys.iter().any(|k| k == known) {
            keys.push(known.to_string());
        }
    }
    keys.sort();
    keys.into_iter()
        .map(|k| {
            let saved = persisted.get(&k).map(|s| s.as_str()).unwrap_or("");
            let (path, origin, source) = check_engine_entry(&k, saved);
            EngineGuardEntry {
                key: k,
                path,
                origin,
                source,
            }
        })
        .collect()
}

/// Frontend hook: the default engine paths for this installation
/// (packaged Resources/bin first, developer tree second):
/// [steady, transient, coupled-1d3d, coupled template case, two-fluid, nodal, pvt, 3d piso].
#[tauri::command]
pub fn default_engines() -> Vec<String> {
    let (steady, transient, coupled, template, twofluid, nodal, pvt) = resolve_default_engines();
    vec![steady, transient, coupled, template, twofluid, nodal, pvt, resolve_default_3d_engine()]
}

/// One built-in case template: a kernel-verified case dictionary shipped with
/// the app (Resources/cases/<id>.dict) or the developer tree
/// (tests/cases/<id>/case.dict). Loading one loads a case the engine has
/// already been verified against byte-for-byte.
#[derive(Serialize)]
pub struct TemplateEntry {
    pub id: String,
    pub name: String,
    pub path: String,
}

/// The template library. Every id names a case that is part of the CTest
/// regression suite, so a template is by construction a case the kernel
/// accepts and produces checked physics for.
pub fn resolve_case_templates() -> Vec<TemplateEntry> {
    const TEMPLATES: &[(&str, &str)] = &[
        ("steadyNetwork", "稳态集输管网（基础）"),
        ("steadyEquipmentValve", "稳态节流阀（ laminar 阀律）"),
        ("steadyEquipmentPump", "稳态离心泵（亲和律闭环）"),
        ("steadyNetworkMultiphase", "稳态黑油多相集输（Beggs-Brill）"),
        ("transientBlowdown", "瞬态放空（罐排空 2x2 解析）"),
        ("twoFluidTerrainSlug", "地形段塞（捕集-行进-卸载弛豫振荡）"),
        ("coupled1d3d", "1D↔3D 稳态单边耦合（网络嵌单 3D 块）"),
        ("transientCoupled1d3d", "1D↔3D 瞬态单边耦合（时间步进单块）"),
        ("coupled1d3dMulti", "1D↔3D 稳态多边耦合（多耦合边同台）"),
        ("transientCoupledMulti1d3d", "1D↔3D 瞬态多边耦合（逐边惰性/形状项开关）"),
        ("nodalVogel", "节点分析（Vogel IPR × Beggs-Brill 垂直举升）"),
        ("pvtFlash", "PVT 闪蒸（烃组分 + 黏度/表面张力）"),
        ("startedChannel", "3D 通道启动（PISO，体积力驱动 + VTU 场）"),
        // E1 (§5.181): 3D family templates - each pairs a registered 3D
        // engine with its engine-verified case (see THREE_D_FAMILY).
        ("poiseuilleChannel", "3D 泊肃叶通道（SIMPLE 稳态解析剖面）"),
        ("vofDroplet", "3D VOF 液滴（表面张力界面捕捉）"),
        ("compressibleNsSod", "3D 可压缩 NS（Sod 激波管）"),
        ("advectionDiffusion", "3D 标量输运（对流-扩散）"),
        ("dpmChannel", "3D DPM 颗粒通道（单向耦合）"),
        ("radiationP1Slab", "3D P1 辐射（灰色介质平板）"),
        ("combustionFixedOxidiser", "3D 燃烧（固定氧化剂一步化学）"),
        ("lesSgs", "3D LES 亚格子输运"),
        ("meltingFront", "3D 熔化前沿（相变）"),
        ("cavitationVenturi", "3D Venturi 空化"),
        ("3dEulerEulerPvt", "3D Euler-Euler 双流体（PVT 两相）"),
        ("rsmShear", "3D RSM 雷诺应力（LRR）"),
        ("chtTwoLayer", "3D CHT 共轭传热（两层面板）"),
        ("slidingMesh", "3D 滑移网格（旋转环空）"),
        ("overset", "3D Overset 重叠网格"),
        ("fsi", "3D FSI 流固耦合（弹性壁）"),
        ("aleTranslation", "3D ALE 动网格（刚体平移 GCL）"),
        // §5.281 族（批 17/17b/18）：油嘴 / API 油嘴 / 多相泵图点元，
        // 每个都对应一条 CTest 已验证算例（verify.twoPhaseChokes /
        // verify.apiChokes / verify.multiphasePumpMap），点元引擎消费其闭式物理。
        ("twoPhaseChokes", "两相临界流油嘴（Gilbert 族）"),
        ("apiChokes", "API 油嘴（API14B / API11V2 喷嘴孔口）"),
        ("multiphasePumpMap", "Framo 多相泵图（GVF×FN 表插值 + 气锁）"),
    ];
    let mut out = Vec::new();
    for (id, name) in TEMPLATES {
        // packaged path wins when it exists (the .app carries the same dicts)
        let path = std::env::current_exe().ok().and_then(|exe| {
            exe.ancestors()
                .find(|a| a.file_name().map(|n| n == "Contents").unwrap_or(false))
                .map(|contents| {
                    contents
                        .join("Resources/cases")
                        .join(format!("{id}.dict"))
                })
        });
        let chosen = match path {
            Some(p) if p.exists() => p,
            _ => resolve_case_path(id),
        };
        out.push(TemplateEntry {
            id: (*id).to_string(),
            name: (*name).to_string(),
            path: path_text(&chosen),
        });
    }
    out
}

/// E5: the Beggs-Brill four regime boundaries, ported 1:1 from the kernel's
/// single source of truth `beggsBrillPattern` (src/1d/src/beggsBrill.cpp,
/// D4 / §5.85). The frontend's regimemap.js carries a hardcoded copy of these
/// closed forms; this command lets it reconcile against the same formulas the
/// Rust layer owns, and a unit test reconciles *this* against the C++ engine's
/// printed L1..L4 report so a kernel-side formula change cannot drift silently.
pub(crate) fn beggs_brill_boundaries_impl(lambda: f64) -> [f64; 4] {
    [
        316.0 * lambda.powf(0.302),
        0.0009252 * lambda.powf(-2.4684),
        0.1 * lambda.powf(-1.4516),
        0.5 * lambda.powf(-6.738),
    ]
}

#[tauri::command]
pub fn beggs_brill_boundaries(lambda: f64) -> [f64; 4] {
    beggs_brill_boundaries_impl(lambda)
}

/// Frontend hook: the built-in template library entries.
#[tauri::command]
pub fn case_templates() -> Vec<TemplateEntry> {
    resolve_case_templates()
}

/// Spawn an engine executable with a case file and parse its stdout.
#[tauri::command]
pub fn run_case(case_path: String, exe_path: String) -> Result<SolverSummary, String> {
    let output = std::process::Command::new(&exe_path)
        .arg(&case_path)
        .output()
        .map_err(|e| format!("failed to spawn '{exe_path}': {e}"))?;

    if !output.status.success() {
        return Err(format!(
            "'{exe_path}' exited with {}: {}",
            output.status,
            String::from_utf8_lossy(&output.stderr).trim()
        ));
    }

    let stdout = String::from_utf8_lossy(&output.stdout);
    Ok(parse_solver_output(&stdout))
}

/// Convenience command for the editor: validate the text, write it to a
/// temporary dictionary, run the engine, then clean up.
#[tauri::command]
pub fn run_case_text(case_text: String, exe_path: String) -> Result<SolverSummary, String> {
    let _ = parse_case_text(&case_text)?;

    let path = std::env::temp_dir().join(format!(
        "chflow_gui_case_{}_{}.dict", std::process::id(), unique_tmp_id()));
    std::fs::write(&path, &case_text)
        .map_err(|e| format!("failed to write temporary case file: {e}"))?;
    let result = run_case(path.to_string_lossy().into_owned(), exe_path);
    let _ = std::fs::remove_file(&path);
    result
}

/// Validate case text from the frontend without running the engine.
#[tauri::command]
pub fn validate_case(case_text: String) -> Result<NetworkCase, String> {
    parse_case_text(&case_text)
}

/// One row of the parallel sweep: per-index result so order is preserved
/// regardless of which worker finished when.
#[derive(Debug, Clone, Serialize)]
pub struct RunRow {
    pub ok: bool,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub summary: Option<SolverSummary>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub error: Option<String>,
}

/// Run many case texts concurrently through the same engine binary — the
/// parameter sweep's batch primitive. Each row keeps its input index (the
/// frontend maps values to rows positionally), workers are scoped threads
/// capped by both `available_parallelism` and 8 (process storms are worse
/// than queueing), and every temporary dict is uniquely named so workers
/// never share a file.
#[tauri::command]
pub fn run_case_texts(texts: Vec<String>, exe_path: String) -> Vec<RunRow> {
    if texts.is_empty() {
        return Vec::new();
    }
    let workers = std::cmp::min(
        std::thread::available_parallelism().map(|n| n.get()).unwrap_or(4),
        texts.len(),
    )
    .min(8);
    let rows: std::sync::Mutex<Vec<Option<RunRow>>> =
        std::sync::Mutex::new((0..texts.len()).map(|_| None).collect());
    let next = std::sync::atomic::AtomicUsize::new(0);
    std::thread::scope(|scope| {
        for _ in 0..workers {
            let next = &next;
            let rows = &rows;
            let texts = &texts;
            let exe_path = &exe_path;
            scope.spawn(move || loop {
                let i = next.fetch_add(1, std::sync::atomic::Ordering::SeqCst);
                if i >= texts.len() {
                    break;
                }
                let row = match run_case_text(texts[i].clone(), exe_path.clone()) {
                    Ok(summary) => RunRow {
                        ok: true,
                        summary: Some(summary),
                        error: None,
                    },
                    Err(e) => RunRow {
                        ok: false,
                        summary: None,
                        error: Some(e),
                    },
                };
                rows.lock().expect("sweep row mutex")[i] = Some(row);
            });
        }
    });
    rows.into_inner()
        .expect("sweep rows mutex")
        .into_iter()
        .enumerate()
        .map(|(i, r)| {
            r.unwrap_or_else(|| RunRow {
                ok: false,
                summary: None,
                error: Some(format!("sweep row {i} never finished")),
            })
        })
        .collect()
}

/// Run a transient case, writing its text to a temp dictionary and parsing the
/// time series from stdout. The case must carry a `time{}` block.
#[tauri::command]
pub fn run_transient_text(case_text: String, exe_path: String) -> Result<TransientSeries, String> {
    let case = parse_case_text(&case_text)?;
    if case.time.is_none() {
        return Err("transient case needs a time{} block (dt, endTime)".to_string());
    }
    let path = std::env::temp_dir().join(format!(
        "chflow_gui_transient_{}_{}.dict", std::process::id(), unique_tmp_id()));
    std::fs::write(&path, &case_text)
        .map_err(|e| format!("failed to write temporary case file: {e}"))?;
    let output = std::process::Command::new(&exe_path)
        .arg(&path)
        .output()
        .map_err(|e| format!("failed to spawn '{exe_path}': {e}"));
    let _ = std::fs::remove_file(&path);
    let output = output?;
    if !output.status.success() {
        return Err(format!(
            "'{exe_path}' exited with {}: {}",
            output.status,
            String::from_utf8_lossy(&output.stderr).trim()
        ));
    }
    parse_transient_output(&String::from_utf8_lossy(&output.stdout))
}

/// One row of the transient what-if batch. `series` is positionally aligned
/// with the frontend's parameter values, just like `RunRow` for steady sweeps.
#[derive(Debug, Clone, Serialize)]
pub struct TransientRunRow {
    pub ok: bool,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub series: Option<TransientSeries>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub error: Option<String>,
}

/// Run many transient case texts through the same engine binary concurrently.
/// The scoped worker pool mirrors `run_case_texts` (capped at 8 workers, unique
/// temp dictionary per row); the row index is preserved regardless of which
/// worker finished first. This is the batch primitive for transient what-if
/// sweeps: one an offline case text per parameter value, all real engine runs.
#[tauri::command]
pub fn run_transient_texts(texts: Vec<String>, exe_path: String) -> Vec<TransientRunRow> {
    if texts.is_empty() {
        return Vec::new();
    }
    let workers = std::cmp::min(
        std::thread::available_parallelism().map(|n| n.get()).unwrap_or(4),
        texts.len(),
    )
    .min(8);
    let rows: std::sync::Mutex<Vec<Option<TransientRunRow>>> =
        std::sync::Mutex::new((0..texts.len()).map(|_| None).collect());
    let next = std::sync::atomic::AtomicUsize::new(0);
    std::thread::scope(|scope| {
        for _ in 0..workers {
            let next = &next;
            let rows = &rows;
            let texts = &texts;
            let exe_path = &exe_path;
            scope.spawn(move || loop {
                let i = next.fetch_add(1, std::sync::atomic::Ordering::SeqCst);
                if i >= texts.len() {
                    break;
                }
                let row = match run_transient_text(texts[i].clone(), exe_path.clone()) {
                    Ok(series) => TransientRunRow {
                        ok: true,
                        series: Some(series),
                        error: None,
                    },
                    Err(e) => TransientRunRow {
                        ok: false,
                        series: None,
                        error: Some(e),
                    },
                };
                rows.lock().expect("transient sweep row mutex")[i] = Some(row);
            });
        }
    });
    rows.into_inner()
        .expect("transient sweep rows mutex")
        .into_iter()
        .enumerate()
        .map(|(i, r)| {
            r.unwrap_or_else(|| TransientRunRow {
                ok: false,
                series: None,
                error: Some(format!("transient sweep row {i} never finished")),
            })
        })
        .collect()
}

// ---------------------------------------------------------------------------
// Nodal analysis (U2): IPR-VLP working point + batched VLP sampling
// ---------------------------------------------------------------------------

/// One `chflow-1d-nodal` result: the IPR declaration echo, the static column,
/// the working point (rate / bottom-hole pressure) and the solve status.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct NodalSummary {
    pub ipr_form: String,
    pub p_res: f64,
    pub q_max: f64,
    pub static_p: f64,
    pub rate: f64,
    pub pwf: f64,
    pub holdup: f64,
    pub regime: String,
    pub iterations: u64,
    pub flows: bool,
    pub converged: bool,
}

/// Parse the stdout of `chflow-1d-nodal`. The app emits (12 significant
/// digits, [chflow] prefix tolerated):
///   `nodal: ipr <form> p_res <p> qmax <q>, well ...`
///   `column p <p> (the rate-0 static column)`
///   `well q <q> pwf <p> pth <p>`
///   `well holdup <hl> regime <name>`
///   `nodal solved: iterations=N flows=true|false (converged|NOT converged)`
/// Pure function, unit-testable without the engine.
pub fn parse_nodal_output(out: &str) -> Result<NodalSummary, String> {
    let mut s = NodalSummary {
        ipr_form: String::new(),
        p_res: f64::NAN,
        q_max: f64::NAN,
        static_p: f64::NAN,
        rate: f64::NAN,
        pwf: f64::NAN,
        holdup: f64::NAN,
        regime: String::new(),
        iterations: 0,
        flows: false,
        converged: false,
    };
    let mut saw_well = false;
    let mut saw_solved = false;
    for raw in out.lines() {
        let line = raw.trim().replace("[chflow] ", "");
        let line = line.trim();
        let toks: Vec<&str> = line.split_whitespace().collect();
        if toks.len() >= 7 && toks[0] == "nodal:" && toks[1] == "ipr" {
            s.ipr_form = toks[2].to_string();
            if toks[3] == "p_res" {
                s.p_res = toks[4].parse().unwrap_or(f64::NAN);
            }
            if toks[5] == "qmax" {
                s.q_max = toks[6].trim_end_matches(',').parse().unwrap_or(f64::NAN);
            }
        } else if toks.len() >= 2 && toks[0] == "column" && toks[1] == "p" {
            s.static_p = toks[2].parse().unwrap_or(f64::NAN);
        } else if toks.len() >= 4 && toks[0] == "well" && toks[1] == "q" {
            s.rate = toks[2].parse().unwrap_or(f64::NAN);
            if toks[3] == "pwf" {
                s.pwf = toks.get(4).and_then(|v| v.parse().ok()).unwrap_or(f64::NAN);
            }
            saw_well = true;
        } else if toks.len() >= 4 && toks[0] == "well" && toks[1] == "holdup" {
            s.holdup = toks[2].parse().unwrap_or(f64::NAN);
            if toks[3] == "regime" {
                s.regime = toks.get(4).copied().unwrap_or("").to_string();
            }
        } else if line.starts_with("nodal solved:") {
            s.iterations = after_key_u64(line, "iterations=");
            s.flows = line.contains("flows=true");
            s.converged = line.contains("(converged)") && !line.contains("(NOT converged)");
            saw_solved = true;
        }
    }
    if !saw_well || !saw_solved {
        return Err("not chflow-1d-nodal output (missing well/nodal solved line)".to_string());
    }
    Ok(s)
}

fn after_key_u64(line: &str, key: &str) -> u64 {
    let pos = match line.find(key) {
        Some(p) => p + key.len(),
        None => return 0,
    };
    line[pos..]
        .split_whitespace()
        .next()
        .unwrap_or("0")
        .parse()
        .unwrap_or(0)
}

/// Run one nodal case text through `chflow-1d-nodal` and parse the working
/// point. Unlike `run_case_text` there is no network validation: a nodal
/// dictionary is not a network case.
pub fn run_nodal_text(case_text: String, exe_path: String) -> Result<NodalSummary, String> {
    let path = std::env::temp_dir().join(format!(
        "chflow_gui_nodal_{}_{}.dict", std::process::id(), unique_tmp_id()));
    std::fs::write(&path, &case_text)
        .map_err(|e| format!("failed to write temporary case file: {e}"))?;
    let output = std::process::Command::new(&exe_path)
        .arg(&path)
        .output()
        .map_err(|e| format!("failed to spawn '{exe_path}': {e}"));
    let _ = std::fs::remove_file(&path);
    let output = output?;
    if !output.status.success() {
        return Err(format!(
            "'{exe_path}' exited with {}: {}",
            output.status,
            String::from_utf8_lossy(&output.stderr).trim()
        ));
    }
    parse_nodal_output(&String::from_utf8_lossy(&output.stdout))
}

/// One row of the nodal batch (VLP sampling): positionally aligned with the
/// input texts, like `RunRow` / `TransientRunRow`.
#[derive(Debug, Clone, Serialize)]
pub struct NodalRunRow {
    pub ok: bool,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub summary: Option<NodalSummary>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub error: Option<String>,
}

/// Run many nodal case texts concurrently through the same engine binary —
/// the VLP-curve sampler's batch primitive (one linear-IPR variant per
/// productivity index; every working point lies on the wellbore's VLP curve).
/// Same scoped worker pool as `run_case_texts` / `run_transient_texts`.
#[tauri::command]
pub fn run_nodal_texts(texts: Vec<String>, exe_path: String) -> Vec<NodalRunRow> {
    if texts.is_empty() {
        return Vec::new();
    }
    let workers = std::cmp::min(
        std::thread::available_parallelism().map(|n| n.get()).unwrap_or(4),
        texts.len(),
    )
    .min(8);
    let rows: std::sync::Mutex<Vec<Option<NodalRunRow>>> =
        std::sync::Mutex::new((0..texts.len()).map(|_| None).collect());
    let next = std::sync::atomic::AtomicUsize::new(0);
    std::thread::scope(|scope| {
        for _ in 0..workers {
            let next = &next;
            let rows = &rows;
            let texts = &texts;
            let exe_path = &exe_path;
            scope.spawn(move || loop {
                let i = next.fetch_add(1, std::sync::atomic::Ordering::SeqCst);
                if i >= texts.len() {
                    break;
                }
                let row = match run_nodal_text(texts[i].clone(), exe_path.clone()) {
                    Ok(summary) => NodalRunRow { ok: true, summary: Some(summary), error: None },
                    Err(e) => NodalRunRow { ok: false, summary: None, error: Some(e) },
                };
                rows.lock().expect("nodal row mutex")[i] = Some(row);
            });
        }
    });
    rows.into_inner()
        .expect("nodal rows mutex")
        .into_iter()
        .enumerate()
        .map(|(i, r)| {
            r.unwrap_or_else(|| NodalRunRow {
                ok: false,
                summary: None,
                error: Some(format!("nodal row {i} never finished")),
            })
        })
        .collect()
}

// ---------------------------------------------------------------------------
// PVT flash report (U4): run chflow-pvt and hand the raw report to the
// frontend parser (the flash case dictionary is not a network case, so there
// is no Rust-side validation; parsing is JS-side like the two-fluid frames).
// ---------------------------------------------------------------------------

/// Write a flash case text to a temporary dictionary, run `chflow-pvt` on it
/// and return its raw stdout (the JS `parsePvtOutput` turns it into curves).
#[tauri::command]
pub fn run_pvt_text(case_text: String, exe_path: String) -> Result<String, String> {
    let path = std::env::temp_dir().join(format!(
        "chflow_gui_pvt_{}_{}.dict", std::process::id(), unique_tmp_id()));
    std::fs::write(&path, &case_text)
        .map_err(|e| format!("failed to write temporary case file: {e}"))?;
    let output = std::process::Command::new(&exe_path)
        .arg(&path)
        .output()
        .map_err(|e| format!("failed to spawn '{exe_path}': {e}"));
    let _ = std::fs::remove_file(&path);
    let output = output?;
    if !output.status.success() {
        return Err(format!(
            "'{exe_path}' exited with {}: {}",
            output.status,
            String::from_utf8_lossy(&output.stderr).trim()
        ));
    }
    Ok(String::from_utf8_lossy(&output.stdout).into_owned())
}

// ---------------------------------------------------------------------------
// Tests (no WebView required)
// ---------------------------------------------------------------------------

#[cfg(test)]
mod tests {
    use super::*;
    use std::path::Path;

    // ---- 5.673 MPI parallel-run entry: rank gate + launcher resolution -----
    #[test]
    fn mpi_rank_gate_accepts_1_to_6_and_refuses_0_or_more() {
        assert_eq!(validate_mpi_ranks(1), Ok(1));
        assert_eq!(validate_mpi_ranks(2), Ok(2));
        assert_eq!(validate_mpi_ranks(MPI_MAX_RANKS), Ok(MPI_MAX_RANKS));
        assert!(validate_mpi_ranks(0).unwrap_err().contains(">= 1"));
        let e = validate_mpi_ranks(MPI_MAX_RANKS + 1).unwrap_err();
        assert!(e.contains("超过上限") && e.contains(&MPI_MAX_RANKS.to_string()), "{e}");
    }

    #[test]
    fn mpi_engine_registry_is_consistent() {
        assert_eq!(MPI_ENGINES.len(), 5);
        let mut keys: Vec<&str> = MPI_ENGINES.iter().map(|r| r.0).collect();
        keys.sort();
        keys.dedup();
        assert_eq!(keys.len(), MPI_ENGINES.len(), "duplicate engine key");
        for (key, bin, label) in MPI_ENGINES {
            assert!(!key.is_empty() && !label.is_empty());
            assert!(bin.starts_with("chflow-3d-mpi-"), "{bin}");
        }
        // the AMR entry (5.672) is the default the dev verification exercises
        assert!(MPI_ENGINES.iter().any(|r| r.1 == "chflow-3d-mpi-amr"));
    }

    #[test]
    fn cmake_cache_mpiexec_launcher_is_parsed_and_preferred_over_path() {
        let cache = "# comment\nMPIEXEC:FILEPATH=/usr/bin/false\nMPIEXEC_EXECUTABLE:FILEPATH=/opt/openmpi/bin/mpiexec\nMPIEXEC_EXECUTABLE-ADVANCED:INTERNAL=1\n";
        assert_eq!(parse_cmake_mpiexec(cache).as_deref(), Some("/opt/openmpi/bin/mpiexec"));
        assert_eq!(parse_cmake_mpiexec("OTHER=1\n"), None);
        let td = std::env::temp_dir().join(format!("chflow_mpiexec_build_{}", std::process::id()));
        let build_dir = td.join("build");
        let pkg_dir = td.join("pkg");
        for d in [&build_dir, &pkg_dir] {
            std::fs::create_dir_all(d).unwrap();
            std::fs::write(d.join("mpiexec"), b"#!/bin/sh\n").unwrap();
        }
        let build_bin = build_dir.join("mpiexec");
        let pkg_bin = pkg_dir.join("mpiexec");
        // build-cache launcher beats PATH / extra dirs
        let got = resolve_mpiexec_with_build(
            None,
            Some(path_text(&build_bin)),
            None,
            Some(path_text(&td)),
            &[],
        );
        assert_eq!(got, path_text(&build_bin));
        // packaged launcher still beats the build-cache launcher
        let got = resolve_mpiexec_with_build(
            None,
            Some(path_text(&build_bin)),
            Some(pkg_bin.clone()),
            Some(path_text(&td)),
            &[],
        );
        assert_eq!(got, path_text(&pkg_bin));
        // env override beats everything
        let got = resolve_mpiexec_with_build(
            Some(path_text(&build_bin)),
            None,
            Some(pkg_bin.clone()),
            None,
            &[],
        );
        assert_eq!(got, path_text(&build_bin));
        // a stale build-cache path is skipped
        let got = resolve_mpiexec_with_build(
            None,
            Some(path_text(&td.join("gone"))),
            None,
            Some(path_text(&td)),
            &[],
        );
        assert_eq!(got, "");
        let _ = std::fs::remove_dir_all(&td);
    }

    #[test]
    fn mpiexec_resolution_prefers_env_then_packaged_then_path() {
        let td = std::env::temp_dir().join(format!("chflow_mpiexec_test_{}", std::process::id()));
        let env_dir = td.join("env");
        let pkg_dir = td.join("pkg");
        let path_dir = td.join("path");
        let extra_dir = td.join("extra");
        for d in [&env_dir, &pkg_dir, &path_dir, &extra_dir] {
            std::fs::create_dir_all(d).unwrap();
            std::fs::write(d.join("mpiexec"), b"#!/bin/sh\n").unwrap();
        }
        let env_bin = env_dir.join("mpiexec");
        let pkg_bin = pkg_dir.join("mpiexec");
        // 1. a real env override wins over packaged/PATH/extra
        let got = resolve_mpiexec_with(
            Some(path_text(&env_bin)),
            Some(pkg_bin.clone()),
            Some(path_text(&path_dir)),
            &[extra_dir.clone()],
        );
        assert_eq!(got, path_text(&env_bin));
        // 2. a bogus env override is skipped, packaged wins over PATH
        let got = resolve_mpiexec_with(
            Some(path_text(&td.join("nope"))),
            Some(pkg_bin.clone()),
            Some(path_text(&path_dir)),
            &[extra_dir.clone()],
        );
        assert_eq!(got, path_text(&pkg_bin));
        // 3. no packaged -> PATH wins over extra dirs
        let got = resolve_mpiexec_with(None, None, Some(path_text(&path_dir)), &[extra_dir.clone()]);
        assert_eq!(got, path_text(&path_dir.join("mpiexec")));
        // 4. only extra dirs -> resolves there
        let got = resolve_mpiexec_with(None, None, Some(String::new()), &[extra_dir.clone()]);
        assert_eq!(got, path_text(&extra_dir.join("mpiexec")));
        // 5. nothing anywhere -> empty string (frontend refuses to start)
        let got = resolve_mpiexec_with(None, None, Some(String::new()), &[]);
        assert_eq!(got, "");
        let _ = std::fs::remove_dir_all(&td);
    }

    const SAMPLE_CASE: &str = r#"
        // minimal three-node network
        solver { type steadyNetwork; }
        nodes
        {
            A { pressure 3.0e4; }
            B { pressure 2.0e4; }
            E {};
        }
        pipes
        {
            P1 { from A; to E; length 20; diameter 0.02; }
            P2 { from E; to B; length 20; diameter 0.02; }
        }
        sources
        {
            E { rate 1e-6; }
        }
    "#;

    const SAMPLE_OUT: &str = "\
[chflow] network: 3 nodes, 2 pipes
[chflow] node A p 30000
[chflow] node E p 25000
[chflow] node B p 20000
[chflow] pipe P1 Q 1e-6 v 0.003 Re 50 f 0.5 dp 5000
[chflow] pipe P2 Q -1e-6 v -0.003 Re 50 f 0.5 dp 5000
[chflow] steady solved: iterations=7 residual=1e-9 (converged)
";

    #[test]
    fn resolve_default_engines_returns_existing_paths() {
        let (steady, transient, coupled, template, twofluid, nodal, pvt) = resolve_default_engines();
        // At least one of the two layouts must resolve: the packaged
        // Resources/bin (only inside a bundle) or the developer tree
        // (always present after a CMake build in CI/dev).
        let dev_root = Path::new(env!("CARGO_MANIFEST_DIR")).parent().unwrap().join("build");
        if dev_root.exists() {
            let stem = |n: &str| format!("{n}{}", std::env::consts::EXE_SUFFIX);
            assert!(steady.ends_with(&stem("chflow-1d-steady")));
            assert!(transient.ends_with(&stem("chflow-1d-transient")));
            assert!(coupled.ends_with(&stem("chflow-coupled-1d3d")));
            assert!(Path::new(&steady).exists(), "dev fallback {steady} must exist");
            assert!(Path::new(&transient).exists(), "dev fallback {transient} must exist");
            assert!(Path::new(&coupled).exists(), "dev fallback {coupled} must exist");
            assert!(Path::new(&twofluid).exists(), "dev fallback {twofluid} must exist");
            assert!(Path::new(&nodal).exists(), "dev fallback {nodal} must exist");
            assert!(Path::new(&pvt).exists(), "dev fallback {pvt} must exist");
            assert!(
                Path::new(&template).exists() && template.ends_with("coupled1d3d/case.dict"),
                "coupling template {template} must exist"
            );
        }
    }

    /// §5.299: a fresh (or self-identical) persisted path survives the guard.
    #[test]
    fn check_engine_entry_keeps_fresh_persisted_path() {
        let dev = dev_baseline_for_key("steady");
        assert!(dev.exists(), "dev baseline must exist in test env");
        // the dev binary itself as the persisted value: not older than itself
        let (path, origin, source) = check_engine_entry("steady", &path_text(&dev));
        assert_eq!(source, "persisted");
        assert_eq!(path, path_text(&dev));
        assert_eq!(origin, "开发树 build/");
    }

    /// §5.299: a persisted path that no longer exists falls back to the dev
    /// baseline with the explicit `fallback-missing` tag.
    #[test]
    fn check_engine_entry_falls_back_when_persisted_missing() {
        let dev = dev_baseline_for_key("steady");
        assert!(dev.exists());
        let (path, origin, source) = check_engine_entry("steady", "/nonexistent/chflow-1d-steady");
        assert_eq!(source, "fallback-missing");
        assert_eq!(path, path_text(&dev));
        assert_eq!(origin, "开发树 build/");
    }

    /// §5.299: a persisted path older than the freshly built dev baseline is
    /// replaced — this is exactly the "旧内核静默接管" trap.
    #[test]
    fn check_engine_entry_falls_back_when_persisted_stale() {
        let dev = dev_baseline_for_key("steady");
        assert!(dev.exists());
        let tmp = std::env::temp_dir().join("chflow_guard_stale_probe.txt");
        std::fs::write(&tmp, b"stale").unwrap();
        // force the probe strictly older than the dev baseline
        let baseline = fs_mtime(&dev).unwrap() - std::time::Duration::from_secs(3600);
        let f = std::fs::File::options().write(true).open(&tmp).unwrap();
        f.set_modified(baseline).unwrap();
        drop(f);
        let (path, origin, source) = check_engine_entry("steady", &path_text(&tmp));
        let _ = std::fs::remove_file(&tmp);
        assert_eq!(source, "fallback-stale");
        assert_eq!(path, path_text(&dev));
        assert_eq!(origin, "开发树 build/");
    }

    /// §5.299: an empty persisted value resolves straight to the backend.
    #[test]
    fn check_engine_entry_empty_persisted_resolves() {
        let (path, _origin, source) = check_engine_entry("steady", "");
        assert_eq!(source, "resolved");
        assert!(path.ends_with("chflow-1d-steady"));
    }

    /// §5.299: unknown keys fall back to trusting existence alone (no dev
    /// baseline), never to dropping the value.
    #[test]
    fn check_engine_entry_unknown_key_trusts_existing_path() {
        // empty persisted + unknown key -> empty resolve
        let (path, origin, source) = check_engine_entry("not-a-key", "");
        assert_eq!(source, "resolved");
        assert!(path.is_empty());
        assert_eq!(origin, "未解析");
        // existing persisted path + no dev baseline -> trusted as-is
        let (path2, origin2, source2) = check_engine_entry("not-a-key", "/tmp");
        assert_eq!(source2, "persisted");
        assert_eq!(path2, "/tmp");
        assert_eq!(origin2, "自定义路径");
    }

    /// §5.299: resolve_engines_checked always returns an entry for every
    /// persisted key plus the 9 known keys, with a non-empty path for known
    /// keys when the dev tree exists.
    #[test]
    fn resolve_engines_checked_covers_known_and_persisted_keys() {
        let persisted = std::collections::HashMap::from([
            ("steady".to_string(), String::new()),
            ("customKey".to_string(), "/tmp/x".to_string()),
        ]);
        let out = resolve_engines_checked(persisted);
        for must in ["steady", "pointElements", "transient", "coupled", "coupledCase", "twofluid", "nodal", "pvt", "threeD", "customKey"] {
            assert!(out.iter().any(|e| e.key == must), "missing key {must}");
        }
        let steady = out.iter().find(|e| e.key == "steady").unwrap();
        assert!(!steady.path.is_empty());
        assert!(!steady.origin.is_empty());
    }

    #[test]
    fn parse_nodal_output_reads_working_point() {
        let out = "[chflow] nodal: ipr vogel p_res 2.2e7 qmax 0.006, well 2400 m x 0.062 m, wellhead 2.5e6 Pa\n\
                   [chflow] column p 18642604.4027 (the rate-0 static column)\n\
                   [chflow] well q 0.00290785579167 pwf 15120468.4282 pth 2.5e6\n\
                   [chflow] well holdup 0.401234567891 regime distributed\n\
                   [chflow] nodal solved: iterations=9 flows=true (converged)\n";
        let s = parse_nodal_output(out).unwrap();
        assert_eq!(s.ipr_form, "vogel");
        assert_eq!(s.p_res, 2.2e7);
        assert_eq!(s.q_max, 0.006);
        assert_eq!(s.static_p, 18642604.4027);
        assert_eq!(s.rate, 0.00290785579167);
        assert_eq!(s.pwf, 15120468.4282);
        assert_eq!(s.holdup, 0.401234567891);
        assert_eq!(s.regime, "distributed");
        assert_eq!(s.iterations, 9);
        assert!(s.flows);
        assert!(s.converged);
    }

    #[test]
    fn parse_nodal_output_no_flow_and_rejects_noise() {
        let s = parse_nodal_output(
            "nodal: ipr linear p_res 2e7 qmax 0.002, well 1000 m x 0.1 m, wellhead 9e6 Pa\n\
             column p 10500000 (the rate-0 static column)\n\
             well q 0 pwf 10500000 pth 9e6\n\
             nodal solved: iterations=12 flows=false (converged)\n",
        )
        .unwrap();
        assert_eq!(s.rate, 0.0);
        assert!(!s.flows);
        assert!(s.converged);
        assert!(parse_nodal_output("steady solved: iterations=3 residual=1e-9 (converged)").is_err());
    }

    #[test]
    fn run_nodal_texts_keeps_order_and_reports_errors() {
        // Fake engine: /bin/sh on Unix; on Windows an equivalent .cmd stub
        // (findstr gate + PowerShell float math) replays the same three
        // report lines so the order/error contract is tested identically.
        #[cfg(windows)]
        let (tmp, stub) = {
            (
                std::env::temp_dir().join(format!("chflow_gui_nodal_fake_{}.cmd", std::process::id())),
                "@echo off\r\nset \"CFSTUB=%~1\"\r\n\
                 powershell -NoProfile -Command \"$s=Select-String -Path $env:CFSTUB -Pattern 'productivityIndex ([0-9.eE+-]+)' | Select-Object -First 1; \
                 if (-not $s) { exit 0 }; \
                 $j=[double]$s.Matches[0].Groups[1].Value*100; \
                 Write-Output 'nodal: ipr linear p_res 2e7 qmax 1, well 1 m x 1 m, wellhead 1 Pa'; \
                 Write-Output ('well q ' + $j + ' pwf 1234 pth 1'); \
                 Write-Output 'nodal solved: iterations=1 flows=true (converged)'\"\r\n"
                    .to_string(),
            )
        };
        #[cfg(not(windows))]
        let (tmp, stub) = {
            (
                std::env::temp_dir().join(format!("chflow_gui_nodal_fake_{}.sh", std::process::id())),
                "#!/bin/sh\ncat \"$1\" | grep -o 'productivityIndex [0-9.eE+-]*' | awk \
                 '{printf \"nodal: ipr linear p_res 2e7 qmax 1, well 1 m x 1 m, wellhead 1 Pa\\n\"; \
                 printf \"well q %s pwf 1234 pth 1\\n\", $2*100; \
                 printf \"nodal solved: iterations=1 flows=true (converged)\\n\"}'\n"
                    .to_string(),
            )
        };
        std::fs::write(&tmp, stub).unwrap();
        #[cfg(unix)]
        {
            use std::os::unix::fs::PermissionsExt;
            std::fs::set_permissions(&tmp, std::fs::Permissions::from_mode(0o755)).unwrap();
        }
        let mk = |j: &str| format!("ipr {{ form linear; reservoirPressure 2e7; productivityIndex {j}; }}\n");
        let rows = run_nodal_texts(
            vec![mk("0.001"), "not a case".to_string(), mk("0.002")],
            path_text(&tmp),
        );
        let _ = std::fs::remove_file(&tmp);
        assert_eq!(rows.len(), 3);
        assert!(rows[0].ok);
        assert_eq!(rows[0].summary.as_ref().unwrap().rate, 0.1);
        assert!(!rows[1].ok);
        assert!(rows[1].error.as_ref().unwrap().contains("missing well"));
        assert!(rows[2].ok);
        assert_eq!(rows[2].summary.as_ref().unwrap().rate, 0.2);
    }

    #[test]
    fn case_templates_resolve_to_existing_verified_cases() {
        let templates = resolve_case_templates();
        // E1 (§5.181): 10 pre-existing + 10 new 3D family templates + 3 new
        // coupling family templates (transient single-edge / steady multi-edge /
        // transient multi-edge; the steady single-edge coupled1d3d predates them)
        // + 3 §5.281 point-element templates (twoPhaseChokes / apiChokes /
        // multiphasePumpMap, batches 17/17b/18).
        assert_eq!(templates.len(), 33);
        for t in &templates {
            assert!(
                Path::new(&t.path).exists(),
                "template {} ({}) must resolve: {}",
                t.id,
                t.name,
                t.path
            );
        }
        let ids: Vec<&str> = templates.iter().map(|t| t.id.as_str()).collect();
        assert!(ids.contains(&"twoFluidTerrainSlug"));
        assert!(ids.contains(&"coupled1d3d"));
        assert!(ids.contains(&"nodalVogel"));
        assert!(ids.contains(&"pvtFlash"));
        assert!(ids.contains(&"startedChannel"));
        assert!(ids.contains(&"twoPhaseChokes"));
        assert!(ids.contains(&"apiChokes"));
        assert!(ids.contains(&"multiphasePumpMap"));
        // the slug template must end at the verified case file
        let slug = templates.iter().find(|t| t.id == "twoFluidTerrainSlug").unwrap();
        assert!(slug.path.ends_with("twoFluidTerrainSlug/case.dict") || slug.path.ends_with("twoFluidTerrainSlug.dict"));
    }

    /// E1 (§5.181): the 3D engine family registry must resolve every member's
    /// binary (developer tree layout) and its engine-verified case dict.
    #[test]
    fn three_d_family_resolves_binaries_and_verified_cases() {
        let family = resolve_three_d_family();
        assert_eq!(family.len(), THREE_D_FAMILY.len());
        assert_eq!(family.len(), 18);
        // keys are unique and the PISO entry leads the family
        let mut keys: Vec<&str> = family.iter().map(|e| e.key.as_str()).collect();
        assert_eq!(keys[0], "threeD");
        keys.sort_unstable();
        keys.dedup();
        assert_eq!(keys.len(), THREE_D_FAMILY.len(), "family keys must be unique");
        let bins: Vec<&str> = THREE_D_FAMILY.iter().map(|(_, bin, ..)| *bin).collect();
        let mut sorted_bins = bins.to_vec();
        sorted_bins.sort_unstable();
        sorted_bins.dedup();
        assert_eq!(sorted_bins.len(), bins.len(), "family binaries must be unique");
        for e in &family {
            assert!(e.exe.ends_with(&format!("{}{}",
                THREE_D_FAMILY.iter()
                    .find(|(k, ..)| *k == e.key).map(|(_, b, ..)| *b).unwrap(),
                std::env::consts::EXE_SUFFIX)));
            assert!(
                Path::new(&e.case_path).exists(),
                "family case {} must exist: {}",
                e.case_id,
                e.case_path
            );
            assert!(e.case_path.ends_with(&format!("{}/case.dict", e.case_id)));
            assert!(!e.label.is_empty());
        }
        let piso = family.iter().find(|e| e.key == "threeD").unwrap();
        assert!(piso.exe.ends_with(&format!("chflow-piso-foam{}", std::env::consts::EXE_SUFFIX)));
        assert!(piso.case_path.ends_with("startedChannel/case.dict"));
    }

    /// E1 (§5.181): every 3D family case id must be registered as a template
    /// so the template menu and the engine family cannot drift apart.
    #[test]
    fn three_d_family_cases_are_all_registered_templates() {
        let templates = resolve_case_templates();
        let ids: Vec<&str> = templates.iter().map(|t| t.id.as_str()).collect();
        for (key, _bin, case_id, _label) in THREE_D_FAMILY {
            assert!(
                ids.contains(case_id),
                "family engine {key} case {case_id} missing from template registry"
            );
        }
        // the default 3D resolve still points at PISO (frontends persist it)
        assert!(resolve_default_3d_engine()
            .ends_with(&format!("chflow-piso-foam{}", std::env::consts::EXE_SUFFIX)));
        assert!(resolve_three_d_engine_named("chflow-simple-foam")
            .ends_with(&format!("chflow-simple-foam{}", std::env::consts::EXE_SUFFIX)));
    }

    /// E1 (§5.181): every coupling family member must resolve a non-empty
    /// binary (developer tree or packaged layout) and its engine-verified
    /// case dict must exist on disk.
    #[test]
    fn coupled_family_resolves_binaries_and_verified_cases() {
        let family = resolve_coupled_family();
        assert_eq!(family.len(), COUPLED_FAMILY.len());
        assert_eq!(family.len(), 4);
        // keys are unique and the steady single-edge entry leads the family
        let mut keys: Vec<&str> = family.iter().map(|e| e.key.as_str()).collect();
        assert_eq!(keys[0], "coupled");
        keys.sort_unstable();
        keys.dedup();
        assert_eq!(keys.len(), COUPLED_FAMILY.len(), "coupled family keys must be unique");
        let bins: Vec<&str> = COUPLED_FAMILY.iter().map(|(_, bin, ..)| *bin).collect();
        let mut sorted_bins = bins.to_vec();
        sorted_bins.sort_unstable();
        sorted_bins.dedup();
        assert_eq!(sorted_bins.len(), bins.len(), "coupled family binaries must be unique");
        for e in &family {
            let (_, bin, _, _) = COUPLED_FAMILY
                .iter()
                .find(|(k, ..)| *k == e.key)
                .unwrap();
            assert!(!e.exe.is_empty(), "coupled family member {} resolved no binary", e.key);
            assert!(
                e.exe.ends_with(&format!("{bin}{}", std::env::consts::EXE_SUFFIX)),
                "{} exe {} does not end with {bin}", e.key, e.exe);
            assert!(
                Path::new(&e.case_path).exists(),
                "coupled family case {} must exist: {}",
                e.case_id,
                e.case_path
            );
            assert!(e.case_path.ends_with(&format!("{}/case.dict", e.case_id)));
            assert!(!e.label.is_empty());
        }
        let steady = family.iter().find(|e| e.key == "coupled").unwrap();
        assert!(steady.exe.ends_with(&format!("chflow-coupled-1d3d{}", std::env::consts::EXE_SUFFIX)));
        assert!(steady.case_path.ends_with("coupled1d3d/case.dict"));
    }

    /// E1 (§5.181): every coupling family case id must be registered as a
    /// template so the template menu and the coupling family cannot drift.
    #[test]
    fn coupled_family_cases_are_all_registered_templates() {
        let templates = resolve_case_templates();
        let ids: Vec<&str> = templates.iter().map(|t| t.id.as_str()).collect();
        for (key, _bin, case_id, _label) in COUPLED_FAMILY {
            assert!(
                ids.contains(case_id),
                "coupled family engine {key} case {case_id} missing from template registry"
            );
        }
    }

    #[test]
    fn resolve_default_3d_engine_points_at_piso() {
        let p = resolve_default_3d_engine();
        assert!(p.ends_with(&format!("chflow-piso-foam{}", std::env::consts::EXE_SUFFIX)), "got {p}");
        // developer tree fallback must exist when this checkout has a CMake
        // build; an isolated worktree (no build/) still resolves the right
        // name, mirroring the resolve_default_engines test convention.
        let dev_root = Path::new(env!("CARGO_MANIFEST_DIR")).parent().unwrap().join("build");
        if dev_root.exists() {
            assert!(Path::new(&p).exists(), "dev 3D engine {p} must exist");
        }
    }

    /// E5: the Rust port of the Beggs-Brill boundaries must agree with the
    /// L1..L4 the C++ engine prints for every pipe of the shipped flow-pattern
    /// case — this is the runtime reconciliation the frontend copy lacks.
    #[test]
    fn beggs_brill_boundaries_match_engine_report() {
        let (steady, _t, _c, _tmpl, _tf, _n, _p) = resolve_default_engines();
        if !Path::new(&steady).exists() {
            return; // real-engine-if-available convention (packaged layout w/o 1D exe)
        }
        let case = Path::new(env!("CARGO_MANIFEST_DIR"))
            .parent()
            .unwrap()
            .join("tests/cases/steadyFlowPatternMap/case.dict");
        if !case.exists() {
            return;
        }
        let output = std::process::Command::new(&steady)
            .arg(&case)
            .output()
            .expect("spawn chflow-1d-steady");
        assert!(output.status.success());
        let stdout = String::from_utf8_lossy(&output.stdout).into_owned();
        let mut compared = 0usize;
        for line in stdout.lines() {
            // [chflow] pipe <id> ... lambda <l> Nfr <nfr> L1 <a> L2 <b> L3 <c> L4 <d> dp ...
            let grab = |key: &str| -> Option<f64> {
                let idx = line.find(&format!(" {key} "))? + key.len() + 2;
                line[idx..]
                    .split(|c: char| c == ' ')
                    .next()
                    .and_then(|w| w.parse::<f64>().ok())
            };
            let (Some(lam), Some(l1), Some(l2), Some(l3), Some(l4)) = (
                grab("lambda"), grab("L1"), grab("L2"), grab("L3"), grab("L4"),
            ) else {
                continue;
            };
            let rust = beggs_brill_boundaries_impl(lam);
            for (got, want) in [(l1, rust[0]), (l2, rust[1]), (l3, rust[2]), (l4, rust[3])] {
                let scale = want.abs().max(1.0);
                assert!(
                    (got - want).abs() <= 1e-9 * scale,
                    "pipe line '{line}': engine L={got} vs rust {want}"
                );
            }
            compared += 1;
        }
        assert!(
            compared >= 5,
            "expected at least 5 regime report lines, got {compared}"
        );
    }

    // -- job registry -------------------------------------------------------

    #[cfg(unix)]
    fn fake_script(name: &str, body: &str) -> std::path::PathBuf {
        use std::os::unix::fs::PermissionsExt;
        let path = std::env::temp_dir().join(format!(
            "chflow_gui_{}_{}.sh",
            name,
            unique_tmp_id()
        ));
        std::fs::write(&path, body).unwrap();
        let mut perms = std::fs::metadata(&path).unwrap().permissions();
        perms.set_mode(0o755);
        std::fs::set_permissions(&path, perms).unwrap();
        path
    }

    #[cfg(unix)]
    #[test]
    fn job_registry_start_poll_finish() {
        let script = fake_script(
            "jobok",
            "#!/bin/sh\necho '[chflow] node A p 30000'\necho done-line\n",
        );
        let reg = JobRegistry::default();
        let id = spawn_job(&reg, "steady", script.to_str().unwrap(), "case.dict")
            .expect("job starts");
        assert_eq!(id, 0);
        // poll until finished (bounded so a broken pipe cannot hang the test)
        let mut status = None;
        for _ in 0..200 {
            status = poll_job_inner(&reg, id, 0);
            if status.as_ref().map(|s| s.finished).unwrap_or(false) {
                break;
            }
            std::thread::sleep(std::time::Duration::from_millis(20));
        }
        let status = status.expect("job exists");
        assert!(status.finished, "job must finish");
        assert_eq!(status.exit, Some(0));
        assert!(status.output.contains("node A p 30000"), "tail: {}", status.output);
        assert!(status.output.contains("done-line"));
        let _ = std::fs::remove_file(&script);
    }

    #[cfg(unix)]
    #[test]
    fn job_long_output_incremental_poll_keeps_the_head() {
        // Regression: a solve whose output exceeds the old 8 KB tail must still
        // deliver its HEAD. The frontend advances a byte cursor by each delta;
        // concatenating the deltas must reconstruct the complete output.
        let script = fake_script(
            "joblong",
            "#!/bin/sh\necho HEAD-MARK\ni=0\nwhile [ $i -lt 500 ]; do\n\
             echo \"[chflow] node A p $i padding-xxxxxxxxxxxxxxxxxxxx\"\n\
             i=$((i+1))\ndone\necho TAIL-MARK\n",
        );
        let reg = JobRegistry::default();
        let id = spawn_job(&reg, "transient", script.to_str().unwrap(), "case.dict")
            .expect("job starts");
        let mut cursor = 0usize;
        let mut full = String::new();
        let mut finished = false;
        for _ in 0..400 {
            let st = poll_job_inner(&reg, id, cursor).expect("job exists");
            full.push_str(&st.output);
            cursor = st.total;
            if st.finished {
                finished = true;
                break;
            }
            std::thread::sleep(std::time::Duration::from_millis(10));
        }
        assert!(finished, "long job must finish");
        assert!(full.contains("HEAD-MARK"), "head dropped: {} bytes", full.len());
        assert!(full.contains("TAIL-MARK"), "tail missing");
        assert!(full.len() > 8000, "output must exceed the old tail cap ({})", full.len());
        // every one of the 500 numbered lines survived, in order
        let count = full.lines().filter(|l| l.contains("padding-")).count();
        assert_eq!(count, 500, "line count {count}");
        assert!(full.contains("node A p 0 "), "first numbered line lost");
        assert!(full.contains("node A p 499 "), "last numbered line lost");
        let _ = std::fs::remove_file(&script);
    }

    #[cfg(unix)]
    #[test]
    fn job_registry_stop_kills_running_child() {
        let script = fake_script("jobsleep", "#!/bin/sh\nsleep 30\n");
        let reg = JobRegistry::default();
        let id = spawn_job(&reg, "transient", script.to_str().unwrap(), "case.dict")
            .expect("job starts");
        std::thread::sleep(std::time::Duration::from_millis(150));
        let stopped = stop_job_inner(&reg, id).expect("stop works");
        assert!(stopped, "running job is stopped");
        // the stop command wrapper drops the registry entry; emulate it here
        drop_job_inner(&reg, id);
        // the inner poll would now return None
        assert!(poll_job_inner(&reg, id, 0).is_none());
        let _ = std::fs::remove_file(&script);
    }

    #[cfg(unix)]
    #[test]
    fn job_registry_poll_unknown_id_is_none() {
        let reg = JobRegistry::default();
        assert!(poll_job_inner(&reg, 999, 0).is_none());
        assert!(stop_job_inner(&reg, 999).is_err());
    }

    // -- project file io ----------------------------------------------------

    #[test]
    fn project_file_round_trip() {
        let path = std::env::temp_dir().join(format!(
            "chflow_gui_project_{}.json",
            unique_tmp_id()
        ));
        write_text_file(path.to_string_lossy().into_owned(), "{\"model\":1}".into())
            .expect("write works");
        let back = read_text_file(path.to_string_lossy().into_owned()).expect("read works");
        assert_eq!(back, "{\"model\":1}");
        let _ = std::fs::remove_file(&path);
    }

    #[test]
    fn list_vtu_series_filters_and_sorts_vtu_files() {
        let dir = std::env::temp_dir().join(format!(
            "chflow_gui_series_{}",
            unique_tmp_id()
        ));
        std::fs::create_dir_all(&dir).expect("temp dir");
        for name in ["flow_2.vtu", "flow_10.vtu", "notes.txt"] {
            std::fs::write(dir.join(name), "x").expect("write");
        }
        let got = list_vtu_series(dir.to_string_lossy().into_owned()).expect("list works");
        assert_eq!(got.len(), 2, "only .vtu files are listed: {got:?}");
        assert!(got.iter().any(|p| p.ends_with("flow_2.vtu")));
        assert!(got.iter().any(|p| p.ends_with("flow_10.vtu")));
        assert!(got.iter().all(|p| !p.ends_with("notes.txt")));
        let one = list_vtu_series(dir.join("flow_2.vtu").to_string_lossy().into_owned())
            .expect("single file works");
        assert_eq!(one.len(), 1);
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn parse_case_text_valid() {
        let case = parse_case_text(SAMPLE_CASE).expect("sample case parses");
        assert_eq!(case.nodes.len(), 3);
        assert_eq!(case.nodes[0].name, "A");
        assert_eq!(case.nodes[0].pressure, Some(30_000.0));
        assert_eq!(case.nodes[2].name, "E");
        assert_eq!(case.nodes[2].pressure, None);
        assert_eq!(case.pipes.len(), 2);
        assert_eq!((case.pipes[0].from.as_str(), case.pipes[0].to.as_str()), ("A", "E"));
        assert_eq!(case.sources.len(), 1);
        assert_eq!(case.sources[0].node, "E");
        assert_eq!(case.sources[0].rate, 1e-6);
    }

    #[test]
    fn parse_case_text_empty_is_error() {
        assert!(parse_case_text("").is_err());
        assert!(parse_case_text("// just a comment\n# and another\n").is_err());
    }

    #[test]
    fn parse_case_text_bad_line_is_error() {
        let bad = "nodes\n{\n    A { pressure 3e4; }\n    this is not an entry\n}\n";
        let err = parse_case_text(bad).unwrap_err();
        assert!(err.contains("cannot parse entry"), "unexpected error: {err}");
    }

    #[test]
    fn parse_case_text_rejects_unknown_node() {
        let bad = "nodes\n{\n A { pressure 1; }\n}\npipes\n{\n P { from A; to MISSING; }\n}\n";
        let err = parse_case_text(bad).unwrap_err();
        assert!(err.contains("unknown to-node MISSING"), "unexpected error: {err}");
    }

    #[test]
    fn parse_solver_output_full() {
        let s = parse_solver_output(SAMPLE_OUT);
        assert_eq!(s.nodes.len(), 3);
        assert_eq!(s.nodes[1].pressure, 25_000.0);
        assert_eq!(s.pipes.len(), 2);
        assert_eq!(s.pipes[0].q, 1e-6);
        assert_eq!(s.pipes[0].v, 0.003);
        assert_eq!(s.pipes[0].dp, 5000.0);
        assert_eq!(s.pipes[1].q, -1e-6);
        assert_eq!(s.iterations, 7);
        assert_eq!(s.residual, 1e-9);
        assert!(s.converged);
    }

    #[test]
    fn parse_solver_output_not_converged_and_noise() {
        let out = "\
random banner text
[chflow] node X p 1.5
[chflow] pipe R Q 2 v 3 dp 4 Re 10 f 0.2 dpValve 7 CHOKED
[chflow] steady solved: iterations=200 residual=0.03 (NOT converged)
";
        let s = parse_solver_output(out);
        assert_eq!(s.nodes.len(), 1);
        assert_eq!(s.nodes[0].name, "X");
        assert_eq!(s.pipes[0].q, 2.0);
        assert_eq!(s.pipes[0].dp, 4.0);
        assert_eq!(s.iterations, 200);
        assert!(!s.converged);
    }

    // Real stdout captured from build-wt's chflow-1d-steady on
    // steadyNetworkMultiphase (no T token) and steadyThermalProfile (T on
    // the cooled/charged pipes, absent on the isothermal third pipe). The
    // four readout fields must parse back to the exact printed numbers.
    #[test]
    fn parse_solver_output_multiphase_and_thermal_readout() {
        let out = "\
[chflow] node W1 p 4779252.53425
[chflow] pipe P1 Q 0.00399999999959 v 2.1611965691 HL 0.508176818275 regime intermittent m 3.69399779912 oRegime intermittent lambda 0.403886708359 Nfr 5.95357564799 L1 240.313113421 L2 0.00867250429444 L3 0.372866718941 L4 224.90187797 dp 603183.65005 T 336.993817724
[chflow] pipe P3 Q 0.00599999999982 v 2.15876992974 HL 0.495055509992 regime intermittent m 5.54099669908 oRegime intermittent lambda 0.387205359994 Nfr 4.75217083258 L1 237.27138946 L2 0.00962412311043 L3 0.396409743909 L4 298.827882342 dp 176068.884195
[chflow] pipe Mono Q 1e-6 v 0.003 Re 50 f 0.5 dp 5000
[chflow] steady solved: iterations=12 residual=6.81490454346e-11 (converged)
";
        let s = parse_solver_output(out);
        assert_eq!(s.pipes.len(), 3);

        let p1 = &s.pipes[0];
        assert_eq!(p1.holdup, Some(0.508176818275));
        assert_eq!(p1.regime, Some("intermittent".to_string()));
        assert_eq!(p1.regime_outlet, Some("intermittent".to_string()));
        assert_eq!(p1.temperature, Some(336.993817724));

        let p3 = &s.pipes[1];
        assert_eq!(p3.holdup, Some(0.495055509992));
        assert_eq!(p3.regime, Some("intermittent".to_string()));
        assert_eq!(p3.regime_outlet, Some("intermittent".to_string()));
        // The kernel prints no `T` token on this isothermal pipe: absent,
        // not a disguised 0.
        assert_eq!(p3.temperature, None);

        let mono = &s.pipes[2];
        assert_eq!(mono.holdup, None);
        assert_eq!(mono.regime, None);
        assert_eq!(mono.regime_outlet, None);
        assert_eq!(mono.temperature, None);
    }

    #[cfg(unix)]
    #[test]
    fn run_case_with_fake_exe() {
        use std::fs;
        use std::os::unix::fs::PermissionsExt;

        let script = std::env::temp_dir().join(format!(
            "chflow_gui_fake_{}_{}.sh", std::process::id(), unique_tmp_id()));
        fs::write(
            &script,
            "#!/bin/sh\necho '[chflow] node A p 30000'\n\
             echo '[chflow] pipe P1 Q 1.5 v 2 Re 100 f 0.03 dp 400'\n\
             echo '[chflow] steady solved: iterations=7 residual=1e-9 (converged)'\n",
        )
        .unwrap();
        let mut perms = fs::metadata(&script).unwrap().permissions();
        perms.set_mode(0o755);
        fs::set_permissions(&script, perms).unwrap();

        let exe = script.to_string_lossy().into_owned();
        let s = run_case("ignored.dict".into(), exe).expect("fake exe runs");
        assert_eq!(s.nodes[0].pressure, 30_000.0);
        assert_eq!(s.pipes[0].q, 1.5);
        assert_eq!(s.pipes[0].dp, 400.0);
        assert!(s.converged);
        let _ = fs::remove_file(&script);
    }

    #[test]
    fn run_case_missing_exe_is_error() {
        let err = run_case(
            "case.dict".into(),
            "/definitely/not/a/real/chflow-binary".into(),
        )
        .unwrap_err();
        assert!(err.contains("failed to spawn"), "unexpected error: {err}");
    }

    #[test]
    fn run_case_with_real_engine_if_available() {
        // End-to-end smoke test against the actual C++ engine when it has
        // already been built by the top-level CMake project.
        let root = Path::new(env!("CARGO_MANIFEST_DIR")).parent().unwrap();
        let exe = root.join("build/src/1d/apps").join(exe_file("chflow-1d-steady"));
        let case = root.join("tests/cases/steadyAllBelowThreshold/case.dict");
        if !exe.exists() || !case.exists() {
            return;
        }
        let s = run_case(case.to_string_lossy().into_owned(), exe.to_string_lossy().into_owned())
            .expect("real engine runs");
        assert_eq!(s.nodes.len(), 3);
        assert_eq!(s.pipes.len(), 5);
        assert!(s.converged);
    }

    const SAMPLE_TRANSIENT_OUT: &str = "\
[chflow] transient: 2 nodes, 1 pipes, dt=0.0001 endTime=0.3
[chflow] t 0
[chflow] node A p 200000 alpha 0.5 hydrate 0
[chflow] node B p 100000 alpha 0.5 hydrate 0
[chflow] pipe CROSS Q 0
[chflow] t 0.0001
[chflow] node A p 199994.5 alpha 0.4999 hydrate 0.01
[chflow] node B p 100005.5 alpha 0.5001 hydrate 0
[chflow] pipe CROSS Q 9.98e-05
[chflow] transient solved: steps=3000
";

    #[test]
    fn parse_transient_output_full() {
        let s = parse_transient_output(SAMPLE_TRANSIENT_OUT).expect("transient parses");
        assert_eq!(s.dt, 0.0001);
        assert_eq!(s.end_time, 0.3);
        assert_eq!(s.steps, 3000);
        assert_eq!(s.samples.len(), 2);
        assert_eq!(s.node_names, vec!["A", "B"]);
        assert_eq!(s.pipe_names, vec!["CROSS"]);
        assert_eq!(s.samples[0].t, 0.0);
        assert_eq!(s.samples[0].pressure["A"], 200_000.0);
        assert_eq!(s.samples[0].alpha["B"], 0.5);
        assert_eq!(s.samples[0].hydrate["A"], 0.0);
        assert_eq!(s.samples[0].flow["CROSS"], 0.0);
        assert_eq!(s.samples[1].t, 0.0001);
        assert_eq!(s.samples[1].pressure["B"], 100_005.5);
        assert_eq!(s.samples[1].hydrate["A"], 0.01);
        assert_eq!(s.samples[1].flow["CROSS"], 9.98e-5);
    }

    #[test]
    fn parse_transient_output_empty_is_error() {
        assert!(parse_transient_output("banner only\nno samples\n").is_err());
    }

    #[cfg(unix)]
    #[test]
    fn run_transient_text_with_fake_exe() {
        use std::fs;
        use std::os::unix::fs::PermissionsExt;

        let script = std::env::temp_dir().join(format!(
            "chflow_gui_fake_transient_{}_{}.sh", std::process::id(), unique_tmp_id()));
        fs::write(&script, format!("#!/bin/sh\ncat <<'EOF'\n{}\nEOF\n", SAMPLE_TRANSIENT_OUT)).unwrap();
        let mut perms = fs::metadata(&script).unwrap().permissions();
        perms.set_mode(0o755);
        fs::set_permissions(&script, perms).unwrap();

        let case = "nodes\n{\n A { pressure 1; }\n B {}\n}\npipes\n{\n P { from A; to B; }\n}\ntime { dt 0.0001; endTime 0.3; }\n";
        let s = run_transient_text(case.into(), script.to_string_lossy().into_owned())
            .expect("fake transient runs");
        assert_eq!(s.samples.len(), 2);
        assert_eq!(s.steps, 3000);
        let _ = fs::remove_file(&script);
    }

    #[cfg(unix)]
    #[test]
    fn run_transient_texts_keeps_order_and_reports_errors() {
        use std::fs;
        use std::os::unix::fs::PermissionsExt;

        // The fake engine echoes each case's endTime as its last sample time,
        // so a positional mix-up is visible even when workers finish in a
        // different order than the input rows.
        let script = std::env::temp_dir().join(format!(
            "chflow_gui_fake_transient_batch_{}_{}.sh", std::process::id(), unique_tmp_id()));
        fs::write(&script, "#!/bin/sh\n\
            v=$(grep -o 'endTime [0-9.]*' \"$1\" | head -1 | cut -d' ' -f2)\n\
            cat <<EOF\n\
            transient solved: steps=10\n\
            t 0\n\
            node A p 1 alpha 1 hydrate 0\n\
            t $v\n\
            node A p 2 alpha 1 hydrate 0\n\
            pipe P Q 3\n\
            EOF\n").unwrap();
        let mut perms = fs::metadata(&script).unwrap().permissions();
        perms.set_mode(0o755);
        fs::set_permissions(&script, perms).unwrap();

        let case = |end: f64| format!(
            "nodes\n{{\n A {{ pressure 1; }}\n}}\npipes\n{{\n P {{ from A; to A; }}\n}}\n\
             time {{ dt 0.1; endTime {end}; }}\n");
        let texts = vec![case(1.0), case(2.0), case(3.0), case(4.0), case(5.0)];
        let rows = run_transient_texts(texts, script.to_string_lossy().into_owned());
        assert_eq!(rows.len(), 5);
        for (i, row) in rows.iter().enumerate() {
            assert!(row.ok, "row {i} failed: {:?}", row.error);
            let s = row.series.as_ref().unwrap();
            assert_eq!(s.samples.len(), 2);
            assert_eq!(s.samples[1].t, (i + 1) as f64, "row {i} out of order");
            assert_eq!(s.samples[1].pressure["A"], 2.0);
        }
        // One invalid row must not poison the others; its slot carries the
        // engine-side rejection verbatim.
        let bad = "nodes\n{\n A {}\n}\npipes\n{\n P { from A; to A; }\n}\n";
        let mut texts = vec![case(9.0), bad.to_string(), case(8.0)];
        let rows = run_transient_texts(std::mem::take(&mut texts), script.to_string_lossy().into_owned());
        assert!(rows[0].ok);
        assert!(!rows[1].ok);
        assert!(rows[1].error.as_ref().unwrap().contains("time{}"));
        assert!(rows[2].ok);
        assert_eq!(rows[2].series.as_ref().unwrap().samples[1].t, 8.0);
        let _ = fs::remove_file(&script);
    }

    #[test]
    fn run_transient_text_requires_time_block() {
        let case = "nodes\n{\n A {}\n}\npipes\n{\n P { from A; to A; }\n}\n";
        let err = run_transient_text(case.into(), "/no/exe".into()).unwrap_err();
        assert!(err.contains("time{}"), "unexpected error: {err}");
    }

    #[test]
    fn run_transient_text_with_real_engine_if_available() {
        // Round-trip authority: a model serialized by the GUI must be a case
        // the real C++ transient engine accepts and produces a parseable series.
        let root = Path::new(env!("CARGO_MANIFEST_DIR")).parent().unwrap();
        let exe = root.join("build/src/1d/apps/chflow-1d-transient");
        if !exe.exists() {
            return;
        }
        let mut case = parse_case_text(
            "nodes\n{\n A { volume 1; bulkModulus 1e8; pressure 2e5; liquidFraction 0.5; }\n\
             B { volume 1; bulkModulus 1e8; pressure 1e5; liquidFraction 0.5; }\n}\n\
             pipes\n{\n CROSS { from A; to B; length 2.49; diameter 0.0519; }\n}\n\
             time { dt 0.0001; endTime 0.01; reportEvery 1; }\n",
        )
        .expect("case parses");
        // Inject a zero source so both the steady and transient loaders agree.
        case.sources.clear();
        let text = serialize_network_case(&case);
        let series = run_transient_text(text, exe.to_string_lossy().into_owned())
            .expect("serialized case runs in real engine");
        assert!(series.samples.len() >= 2, "expected multiple time samples");
        assert_eq!(series.node_names, vec!["A", "B"]);
        assert_eq!(series.pipe_names, vec!["CROSS"]);
        assert_eq!(series.samples[0].t, 0.0);
        assert_eq!(series.samples[0].pressure["A"], 200_000.0);
        assert!(series.steps >= 100);
    }

    /// Real-engine what-if: the SAME case with two valve-close schedules must
    /// give two genuinely different transient series. The case text is read
    /// from the repository's CTest-verified transientValve regression case,
    /// not a hand-written stand-in.
    #[test]
    fn run_transient_texts_real_engine_what_if() {
        let root = Path::new(env!("CARGO_MANIFEST_DIR")).parent().unwrap();
        let exe = root.join("build/src/1d/apps/chflow-1d-transient");
        if !exe.exists() {
            return;
        }
        let base = std::fs::read_to_string(
            root.join("tests/cases/transientValve/case.dict")).expect("case file");
        let case = |start: f64| base.replace("valveClose { start 2;", &format!(
            "valveClose {{ start {start};"));
        let texts = vec![case(2.0), case(5.0)];
        let rows = run_transient_texts(texts, exe.to_string_lossy().into_owned());
        assert_eq!(rows.len(), 2);
        for (i, row) in rows.iter().enumerate() {
            assert!(row.ok, "row {i} failed: {:?}", row.error);
            assert!(row.series.as_ref().unwrap().samples.len() > 2);
        }
        let a = rows[0].series.as_ref().unwrap();
        let b = rows[1].series.as_ref().unwrap();
        let last_a = a.samples.last().unwrap();
        let last_b = b.samples.last().unwrap();
        let node = &a.node_names[0];
        assert!((last_a.pressure[node] - last_b.pressure[node]).abs() > 1.0,
            "the two valve schedules must change the tank pressure");
    }

    #[test]
    fn serialize_network_case_round_trip() {
        let case = parse_case_text(SAMPLE_CASE).expect("sample parses");
        let text = serialize_network_case(&case);
        let back = parse_case_text(&text).expect("serialized text re-parses");
        assert_eq!(back, case, "round-trip must preserve every field");
    }

    #[test]
    fn serialize_network_case_round_trip_with_blackoil() {
        // §5.304b: the nested `fluid { blackoil { ... } }` block of the
        // multiphase template must survive parse -> serialize, otherwise the
        // template degrades to a single-phase network on every run.
        let text = "fluid\n{\n    blackoil\n    {\n        gasGravity 0.75;\n        oilDensity 850;\n        gor 80;\n        waterCut 0;\n        temperature 340;\n        surfaceTension 0.025;\n    }\n}\nnodes\n{\n A {};\n B { pressure 4.0e6; }\n}\npipes\n{\n P { from A; to B; length 100; diameter 0.1; }\n}\nsources\n{\n S1 { node A; rate 0.004; }\n}\n";
        let case = parse_case_text(text).expect("blackoil case parses");
        let bo = case.fluid.blackoil.as_ref().expect("blackoil block kept");
        assert_eq!(bo.gas_gravity, Some(0.75));
        assert_eq!(bo.oil_density, Some(850.0));
        assert_eq!(bo.gor, Some(80.0));
        assert_eq!(bo.water_cut, Some(0.0));
        assert_eq!(bo.temperature, Some(340.0));
        assert_eq!(bo.surface_tension, Some(0.025));
        let text2 = serialize_network_case(&case);
        assert!(text2.contains("blackoil { gasGravity 0.75;"), "serialize emits blackoil: {text2}");
        let back = parse_case_text(&text2).expect("re-parse");
        assert_eq!(back, case, "blackoil 键必须无损往返");
        // No blackoil block → none emitted (byte-compatible with the M5 form).
        assert!(!serialize_network_case(&parse_case_text(SAMPLE_CASE).unwrap()).contains("blackoil"));
    }

    #[test]
    fn serialize_network_case_round_trip_with_correlations() {
        // §5.304: the per-pipe correlations/rheology panel writes into the
        // case text, and the model must carry the block through parse ->
        // serialize so the run-time dict keeps the law. Plain pipes stay
        // free of correlation tokens.
        let text = "nodes\n{\n A { pressure 1e5; }\n B { pressure 1e5; }\n}\npipes\n{\n P1 { from A; to B; length 1000; diameter 0.05; correlation tuffpSteady; }\n P2 { from A; to B; length 800; diameter 0.05; correlation griffithWallis; flowPattern 2; flowPatternMap TD; correlationVariant 2; hbGriffith true; flowIndex 0.35; consistency 0.08; yieldStress 2.0; }\n}\n";
        let case = parse_case_text(text).expect("correlation case parses");
        assert_eq!(case.pipes[0].correlation, "tuffpSteady");
        assert_eq!(case.pipes[1].correlation, "griffithWallis");
        assert_eq!(case.pipes[1].flow_pattern, 2);
        assert_eq!(case.pipes[1].flow_pattern_map, "TD");
        assert_eq!(case.pipes[1].correlation_variant, 2);
        assert_eq!(case.pipes[1].hb_griffith, "true", "hbGriffith 词键必须进模型（§5.309）");
        assert_eq!(case.pipes[1].power_law_index, 0.35);
        assert_eq!(case.pipes[1].consistency_index, 0.08);
        assert_eq!(case.pipes[1].yield_stress, 2.0);
        let back = parse_case_text(&serialize_network_case(&case)).expect("re-parse");
        assert_eq!(back, case, "相关式/流变键必须无损往返");
        assert!(serialize_network_case(&case).contains("hbGriffith true"), "导出 dict 必须带 hbGriffith 词键（§5.309）");
        assert!(serialize_network_case(&case).contains("correlation tuffpSteady"));
        assert!(!serialize_network_case(&parse_case_text(
            "nodes\n{\n A {};\n}\npipes\n{\n P { from A; to A; }\n}\n",
        ).unwrap())
        .contains("correlation"));
    }

    #[test]
    fn serialize_network_case_round_trip_with_inline_equipment() {
        // valve + pump keys the steadyNetwork kernel reads must survive a
        // parse -> serialize -> parse round trip, and a plain pipe must stay
        // free of device tokens
        let text = "nodes\n{\n A { pressure 1e5; }\n B { pressure 1e5; }\n}\npipes\n{\n P1 { from A; to B; length 1000; diameter 0.05; pumpHead 25; pumpRate 3e-4; pumpShutoffHead 40; }\n P2 { from A; to B; length 800; diameter 0.05; valve 0.012; }\n}\n";
        let case = parse_case_text(text).expect("equipment case parses");
        assert_eq!(case.pipes[0].pump_head, 25.0);
        assert_eq!(case.pipes[0].pump_rate, 3.0e-4);
        assert_eq!(case.pipes[0].pump_shutoff_head, 40.0);
        assert_eq!(case.pipes[0].valve, 0.0);
        assert_eq!(case.pipes[1].valve, 0.012);
        assert_eq!(case.pipes[1].pump_head, 0.0);
        let back = parse_case_text(&serialize_network_case(&case)).expect("re-parse");
        assert_eq!(back, case, "设备键必须无损往返");
        let plain = parse_case_text(
            "nodes\n{\n A {};\n}\npipes\n{\n P { from A; to A; }\n}\n",
        )
        .unwrap();
        assert!(
            !serialize_network_case(&plain).contains("valve"),
            "无设备管段不得输出 valve 键"
        );
    }

    #[test]
    fn serialize_network_case_round_trip_with_time_and_named_source() {
        let text = "\
nodes
{
    A { pressure 5e5; }
    B {}
}
pipes
{
    LINE { from A; to B; length 2.49; diameter 0.0519; roughness 0; elevation 0; }
}
sources
{
    well1 { node A; rate 0.002; }
}
time { dt 0.01; endTime 1; reportEvery 10; }
";
        let case = parse_case_text(text).expect("parse");
        assert_eq!(case.sources[0].name, "well1");
        assert_eq!(case.sources[0].node, "A");
        assert!(case.time.is_some());
        let back = parse_case_text(&serialize_network_case(&case)).expect("re-parse");
        assert_eq!(back, case);
        // Serialized text must be runnable: real loader reads `node` and time.
        assert!(serialize_network_case(&case).contains("node A;"));
        assert!(serialize_network_case(&case).contains("endTime 1"));
    }

    #[test]
    fn device_families_roundtrip_and_stay_absent_when_zero() {
        // Gas-lift valve (§5.89), rod pump (§5.90) and ESP advanced intake —
        // every key the steadyNetwork kernel reads must survive the GUI
        // round-trip, and a plain pipe must stay byte-identical.
        let text = "nodes\n{\n A {}\n B {}\n}\npipes\n{\n \
GL { from A; to B; length 100; diameter 0.05; liftDomePressure 1.6e7; liftAreaRatio 0.31; liftSpringPressure 9e6; liftDischargeCoeff 0.85; liftKappa 1.4; }\n \
RP { from A; to B; length 800; diameter 0.062; rodPlungerDiameter 0.038; rodStrokeLength 2.5; rodStrokesPerMinute 6; rodDiameter 0.0222; rodLength 1200; rodYoungModulus 2.1e11; rodDensity 7850; }\n \
ESP { from A; to B; length 600; diameter 0.05; pumpHead 800; pumpRate 0.01; pumpGasFraction 0.25; pumpIntakePressure 3.5e6; }\n \
PLAIN { from A; to B; length 100; diameter 0.05; }\n}\n";
        let case = parse_case_text(text).expect("parse");
        let gl = &case.pipes[0];
        assert_eq!(gl.lift_dome_pressure, 1.6e7);
        assert_eq!(gl.lift_area_ratio, 0.31);
        assert_eq!(gl.lift_spring_pressure, 9e6);
        assert_eq!(gl.lift_discharge_coeff, 0.85);
        assert_eq!(gl.lift_kappa, 1.4);
        let rp = &case.pipes[1];
        assert_eq!(rp.rod_plunger_diameter, 0.038);
        assert_eq!(rp.rod_strokes_per_minute, 6.0);
        assert_eq!(rp.rod_young_modulus, 2.1e11);
        assert_eq!(rp.rod_density, 7850.0);
        let esp = &case.pipes[2];
        assert_eq!(esp.pump_gas_fraction, 0.25);
        assert_eq!(esp.pump_intake_pressure, 3.5e6);
        assert_eq!(esp.pump_head, 800.0);

        let round = parse_case_text(&serialize_network_case(&case)).expect("re-parse");
        assert_eq!(round, case);
        let text2 = serialize_network_case(&round);
        assert!(text2.contains("liftDomePressure"));
        assert!(text2.contains("rodPlungerDiameter"));
        assert!(text2.contains("pumpGasFraction"));
        assert!(text2.contains("pumpIntakePressure"));
        // Plain pipe: no device keys leak into its serialization.
        assert!(text2.contains(
            "PLAIN { from A; to B; length 100; diameter 0.05; roughness 0; elevation 0; }"
        ));
    }

    #[cfg(unix)]
    #[test]
    fn run_case_texts_runs_every_row_and_keeps_order() {
        use std::fs;
        use std::os::unix::fs::PermissionsExt;

        let script = std::env::temp_dir().join(format!(
            "chflow_gui_fake_batch_{}_{}.sh", std::process::id(), unique_tmp_id()));
        // The fake engine echoes the case name it was handed so the test can
        // assert that result row i came from text i (order preservation under
        // concurrency), and still prints a parseable summary line.
        fs::write(
            &script,
            "#!/bin/sh\ncase_file=\"$1\"\n\
             nodes=$(grep -c 'pressure' \"$case_file\" || true)\n\
             echo \"[chflow] node A p 30000\"\n\
             echo \"[chflow] steady solved: iterations=$nodes residual=1e-9 (converged)\"\n",
        )
        .unwrap();
        let mut perms = fs::metadata(&script).unwrap().permissions();
        perms.set_mode(0o755);
        fs::set_permissions(&script, perms).unwrap();

        // Five texts with 1..5 fixed-pressure nodes: row i must report
        // iterations = i (the fake engine counts `pressure` occurrences),
        // proving results map back to their inputs, not to completion order.
        let texts: Vec<String> = (1..=5)
            .map(|k| {
                // One node per line: the fake engine counts *lines* containing
                // `pressure` (grep -c), so row i must report iterations = i.
                let mut nodes = String::new();
                for j in 0..k {
                    nodes.push_str(&format!(" F{j} {{ pressure 1e5; }}\n"));
                }
                format!(
                    "nodes\n{{\n{nodes}}}\npipes\n{{\n P {{ from F0; to F0; }}\n}}\n"
                )
            })
            .collect();
        let rows = run_case_texts(texts, script.to_string_lossy().into_owned());
        assert_eq!(rows.len(), 5);
        for (i, row) in rows.iter().enumerate() {
            assert!(row.ok, "row {i} failed: {:?}", row.error);
            let s = row.summary.as_ref().expect("summary present");
            assert_eq!(s.iterations, (i + 1) as u64, "row {i} order");
        }
        let _ = fs::remove_file(&script);

        // Missing engine: every row fails loudly, none panics.
        let rows = run_case_texts(
            vec!["nodes\n{\n A {}\n}\n".into(), "nodes\n{\n B {}\n}\n".into()],
            "/definitely/not/a/real/chflow-binary".into(),
        );
        assert_eq!(rows.len(), 2);
        assert!(rows.iter().all(|r| !r.ok && r.error.is_some()));
    }
    #[test]
    fn all_engine_scan_filters_and_categorizes() {
        let root = std::env::temp_dir().join(format!(
            "chflow_engine_scan_test_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&root);
        std::fs::create_dir_all(root.join("3d/apps")).unwrap();
        std::fs::create_dir_all(root.join("1d/apps")).unwrap();
        std::fs::create_dir_all(root.join("3d/apps/CMakeFiles")).unwrap();
        std::fs::write(root.join("3d/apps/chflow-3d-demo"), b"x").unwrap();
        std::fs::write(root.join("1d/apps/chflow-1d-demo"), b"x").unwrap();
        std::fs::write(root.join("3d/apps/chflow-3d-win.exe"), b"x").unwrap();
        std::fs::write(root.join("3d/apps/chflow-3d-demo.so"), b"x").unwrap();
        std::fs::write(root.join("3d/apps/README.txt"), b"x").unwrap();
        std::fs::write(root.join("3d/apps/CMakeFiles/chflow-hidden"), b"x").unwrap();
        let rows = collect_engine_binaries(&root);
        let bins: Vec<&str> = rows.iter().map(|r| r.bin.as_str()).collect();
        assert_eq!(bins, vec!["chflow-1d-demo", "chflow-3d-demo", "chflow-3d-win"]);
        assert_eq!(rows[0].category, "1d");
        assert_eq!(rows[1].category, "3d");
        assert!(rows.iter().all(|r| r.exists));
        let _ = std::fs::remove_dir_all(&root);
    }

}
