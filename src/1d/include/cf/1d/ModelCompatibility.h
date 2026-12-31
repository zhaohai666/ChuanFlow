#ifndef CF_1D_MODEL_COMPATIBILITY_H
#define CF_1D_MODEL_COMPATIBILITY_H

/// 5.729 (MODCOMPAT): the steady-network MODEL COMPATIBILITY MATRIX.
///
/// The steady 1D network app accepts a case made of two independent kinds of
/// declaration:
///
///   the SOLVER MODE -- which hydraulic/thermal closure runs the answer:
///       steady              no thermalCoupling block: the single pressure Newton
///       thermal-picard      thermalCoupling { mode picard; } (the 5.400 fixed point)
///       thermal-implicit    thermalCoupling { mode implicit; } (the 5.426 reduced Newton)
///       thermal-monolithic  thermalCoupling { mode monolithic; } (the 5.462 combined Newton)
///
///   the MODEL FEATURES -- what the network is made of:
///       constant-fluid      fluid { rho; mu; } (the constant-property line)
///       pvt-table           fluid { pvt { pressure/rho/mu; } } (tabulated single phase)
///       live-flash          fluid { pvt { compositional { liveFlash true; } } }
///       black-oil           fluid { blackoil { ... } }
///       tracer              tracers { } (the 5.424 transport, a post-solve pass)
///       stream-tracking     streamTracking { } (the 5.460 gor/water-cut fixed point)
///       composition-tracking compositionTracking { } (the 5.507 molar-mixing fixed point)
///       separator-row       a pipe row declaring separator { }
///       leak-orifice        a pipe declaring leak { }
///       flow-assurance      wax/sand/pig declarations (the 5.6xx outer fixed point)
///
/// A cell (mode, feature) is Supported when a case declaring that feature on that
/// mode solves, and Refused when the loader / solver rejects it with the
/// canonical message substring carried in `reason` (nullptr on Supported).
///
/// WHY A MATRIX: these verdicts used to exist only as scattered cfFatal() bodies
/// in network.cpp and steadyNetworkApp.cpp -- reachable only by running a case.
/// With the matrix in one place the verdicts are queryable (`chflow-1d-steady
/// --compat-matrix`), reportable for a running case (`compatibilityReport {
/// enable true; }` in steadyNetworkApp), and testable as data:
/// tests/check_model_compatibility.py probes every one of the 40 cells with a
/// canonical deck and holds the binary to this table, so a gate that changes
/// cannot drift from the documentation silently.
///
/// BOUNDARIES (deliberate, stated rather than hidden):
///   - This is the steady network app's matrix. The transient, two-fluid and
///     3D apps keep their own gates and are not cells here.
///   - The three thermal modes differ in HOW they close the coupled state
///     (Picard sweep vs a reduced Newton vs a combined Newton) and in the
///     Jacobian builders they accept; on these ten model features they accept
///     and refuse the same set.
///   - A Refused cell is refused by a specific gate: `constant-fluid` on a
///     thermal mode needs a marched fluid because the canonical thermal deck
///     declares wall exchange, which a constant-property pipe cannot carry;
///     `leak-orifice` on a marched fluid is refused because the lumped orifice
///     has one density to read.
///   - `steady` + `composition-tracking` / `stream-tracking` / `flow-assurance`
///     is Supported: those declarations select their own fixed point INSIDE the
///     steady mode; the cell answers "does this mode solve with this feature
///     declared", not "which pass runs first" (the app's dispatch order is
///     flow-assurance > thermal > stream > composition > plain, and the loader
///     already refuses the cross-pass nestings).
#include <vector>

#include "cf/1d/Network.h"

namespace cf::compat
{
enum class Mode
{
    Steady = 0,
    ThermalPicard = 1,
    ThermalImplicit = 2,
    ThermalMonolithic = 3,
};

enum class Feature
{
    ConstantFluid = 0,
    PvtTable = 1,
    LiveFlash = 2,
    BlackOil = 3,
    Tracer = 4,
    StreamTracking = 5,
    CompositionTracking = 6,
    SeparatorRow = 7,
    LeakOrifice = 8,
    FlowAssurance = 9,
};

enum class Status
{
    Supported = 0,
    Refused = 1,
};

struct Cell
{
    Mode mode;
    Feature feature;
    Status status;
    const char* reason; // canonical refusal substring; nullptr on Supported
};

inline const char* modeName(Mode m)
{
    switch (m)
    {
    case Mode::Steady:            return "steady";
    case Mode::ThermalPicard:     return "thermal-picard";
    case Mode::ThermalImplicit:   return "thermal-implicit";
    case Mode::ThermalMonolithic: return "thermal-monolithic";
    }
    return "unknown";
}

inline const char* featureName(Feature f)
{
    switch (f)
    {
    case Feature::ConstantFluid:       return "constant-fluid";
    case Feature::PvtTable:            return "pvt-table";
    case Feature::LiveFlash:           return "live-flash";
    case Feature::BlackOil:            return "black-oil";
    case Feature::Tracer:              return "tracer";
    case Feature::StreamTracking:      return "stream-tracking";
    case Feature::CompositionTracking: return "composition-tracking";
    case Feature::SeparatorRow:        return "separator-row";
    case Feature::LeakOrifice:         return "leak-orifice";
    case Feature::FlowAssurance:       return "flow-assurance";
    }
    return "unknown";
}

inline const char* statusName(Status s)
{
    return s == Status::Supported ? "supported" : "refused";
}

inline int modeCount() { return 4; }
inline int featureCount() { return 10; }

/// The full grid, row-major (mode outer, feature inner). Every (mode, feature)
/// pair appears exactly once.
inline const std::vector<Cell>& matrix()
{
    // Refusal reasons are substrings of the messages the gates actually print;
    // tests/check_model_compatibility.py probes each Refused cell and requires
    // the substring in the binary's output.
    static const char* kNoMarched =
        "without a marched fluid";
    static const char* kStreamThermal =
        "streamTracking composes with thermalCoupling";
    static const char* kCompThermal =
        "compositionTracking composes with thermalCoupling";
    static const char* kFaThermal =
        "flow assurance with thermalCoupling";
    static const char* kLeakConst =
        "constant-property fluid only";
    using M = Mode;
    using F = Feature;
    using S = Status;
    static const std::vector<Cell> t = {
        // ---- steady ------------------------------------------------------
        {M::Steady, F::ConstantFluid, S::Supported, nullptr},
        {M::Steady, F::PvtTable, S::Supported, nullptr},
        {M::Steady, F::LiveFlash, S::Supported, nullptr},
        {M::Steady, F::BlackOil, S::Supported, nullptr},
        {M::Steady, F::Tracer, S::Supported, nullptr},
        {M::Steady, F::StreamTracking, S::Supported, nullptr},
        {M::Steady, F::CompositionTracking, S::Supported, nullptr},
        {M::Steady, F::SeparatorRow, S::Supported, nullptr},
        {M::Steady, F::LeakOrifice, S::Supported, nullptr},
        {M::Steady, F::FlowAssurance, S::Supported, nullptr},
        // ---- thermal-picard ---------------------------------------------
        {M::ThermalPicard, F::ConstantFluid, S::Refused, kNoMarched},
        {M::ThermalPicard, F::PvtTable, S::Supported, nullptr},
        {M::ThermalPicard, F::LiveFlash, S::Supported, nullptr},
        {M::ThermalPicard, F::BlackOil, S::Supported, nullptr},
        {M::ThermalPicard, F::Tracer, S::Supported, nullptr},
        {M::ThermalPicard, F::StreamTracking, S::Refused, kStreamThermal},
        {M::ThermalPicard, F::CompositionTracking, S::Refused, kCompThermal},
        {M::ThermalPicard, F::SeparatorRow, S::Supported, nullptr},
        {M::ThermalPicard, F::LeakOrifice, S::Refused, kLeakConst},
        {M::ThermalPicard, F::FlowAssurance, S::Refused, kFaThermal},
        // ---- thermal-implicit -------------------------------------------
        {M::ThermalImplicit, F::ConstantFluid, S::Refused, kNoMarched},
        {M::ThermalImplicit, F::PvtTable, S::Supported, nullptr},
        {M::ThermalImplicit, F::LiveFlash, S::Supported, nullptr},
        {M::ThermalImplicit, F::BlackOil, S::Supported, nullptr},
        {M::ThermalImplicit, F::Tracer, S::Supported, nullptr},
        {M::ThermalImplicit, F::StreamTracking, S::Refused, kStreamThermal},
        {M::ThermalImplicit, F::CompositionTracking, S::Refused, kCompThermal},
        {M::ThermalImplicit, F::SeparatorRow, S::Supported, nullptr},
        {M::ThermalImplicit, F::LeakOrifice, S::Refused, kLeakConst},
        {M::ThermalImplicit, F::FlowAssurance, S::Refused, kFaThermal},
        // ---- thermal-monolithic -----------------------------------------
        {M::ThermalMonolithic, F::ConstantFluid, S::Refused, kNoMarched},
        {M::ThermalMonolithic, F::PvtTable, S::Supported, nullptr},
        {M::ThermalMonolithic, F::LiveFlash, S::Supported, nullptr},
        {M::ThermalMonolithic, F::BlackOil, S::Supported, nullptr},
        {M::ThermalMonolithic, F::Tracer, S::Supported, nullptr},
        {M::ThermalMonolithic, F::StreamTracking, S::Refused, kStreamThermal},
        {M::ThermalMonolithic, F::CompositionTracking, S::Refused, kCompThermal},
        {M::ThermalMonolithic, F::SeparatorRow, S::Supported, nullptr},
        {M::ThermalMonolithic, F::LeakOrifice, S::Refused, kLeakConst},
        {M::ThermalMonolithic, F::FlowAssurance, S::Refused, kFaThermal},
    };
    return t;
}

/// Row-major cell lookup: index = mode * featureCount() + feature.
inline const Cell& cell(Mode m, Feature f)
{
    return matrix()[static_cast<std::size_t>(m) * static_cast<std::size_t>(featureCount())
                    + static_cast<std::size_t>(f)];
}

/// The mode the case's `thermalCoupling` declaration selects: absent block ->
/// Steady; otherwise the `mode` word (allowed values are validated by the
/// loader, which keeps default "picard").
inline Mode modeOf(const OneDNetwork& net)
{
    if (!net.thermalCoupling.on) return Mode::Steady;
    if (net.thermalCoupling.mode == "implicit") return Mode::ThermalImplicit;
    if (net.thermalCoupling.mode == "monolithic") return Mode::ThermalMonolithic;
    return Mode::ThermalPicard;
}

/// Whether the case declares the given feature. The four fluid classes are
/// mutually exclusive (a case has exactly one of them); the rest are read off
/// their own declarations.
inline bool declared(const OneDNetwork& net, Feature f)
{
    switch (f)
    {
    case Feature::ConstantFluid:
        return !net.hasBlackOil && !net.hasPvtFluid;
    case Feature::PvtTable:
        return net.hasPvtFluid && !net.pvtFluid.liveFlash;
    case Feature::LiveFlash:
        return net.hasPvtFluid && net.pvtFluid.liveFlash;
    case Feature::BlackOil:
        return net.hasBlackOil;
    case Feature::Tracer:
        return net.tracerCount > 0;
    case Feature::StreamTracking:
        return net.streamTracking.on;
    case Feature::CompositionTracking:
        return net.compositionTracking.on;
    case Feature::SeparatorRow:
        for (const NetworkPipe& p : net.pipes)
            if (p.separatorOn) return true;
        return false;
    case Feature::LeakOrifice:
        for (const NetworkPipe& p : net.pipes)
            if (p.leakOn) return true;
        return false;
    case Feature::FlowAssurance:
        if (net.pigging.on) return true;
        for (const NetworkPipe& p : net.pipes)
            if (p.waxDeclared || p.sandDeclared) return true;
        return false;
    }
    return false;
}

struct Row
{
    Mode mode;
    Feature feature;
    bool declared;
    Status status;
    const char* reason;
};

/// The active mode's full row set, each tagged with whether the case declares
/// the feature. This is what `compatibilityReport { enable true; }` prints.
inline std::vector<Row> compatibilityRows(const OneDNetwork& net)
{
    const Mode m = modeOf(net);
    std::vector<Row> rows;
    rows.reserve(static_cast<std::size_t>(featureCount()));
    for (int i = 0; i < featureCount(); ++i)
    {
        const Feature f = static_cast<Feature>(i);
        const Cell& c = cell(m, f);
        rows.push_back({m, f, declared(net, f), c.status, c.reason});
    }
    return rows;
}
} // namespace cf::compat

#endif // CF_1D_MODEL_COMPATIBILITY_H
