#ifndef CF_1D_TRANSIENT_RESULT_JSON_H
#define CF_1D_TRANSIENT_RESULT_JSON_H

/// 5.732 (TRJSON): the unified structured result document of the transient 1D
/// network app (`chflow-1d-transient`).
///
/// WHY: 5.730 (STDRES) gave the steady network app one structured document the
/// kernel writes itself; the transient trace stayed a wall of text (`t <time>`,
/// `node <name> p ... alpha ... hydrate ... [T ...]`, `pipe <name> Q ...`,
/// `volumeOut ...`, `branchOut ...`, `globalOut ...` plus ~20 optional device
/// readout families). Every consumer -- GUI time series, checkers, python
/// scripts -- re-assembled its own object out of those lines. This header
/// defines ONE document `chflow-1d-transient` writes itself, recorded from the
/// same in-memory readout structs the lines print from, so the numbers are the
/// solved numbers (17 significant digits, no wall-clock timestamp: two runs of
/// one case give byte-identical files).
///
/// ENVELOPE:
///
///   {
///     "kind": "chuanflow-transient-result",
///     "version": 1,
///     "meta":   { "kernel": "chflow-1d-transient", "unitSystem": "SI",
///                 "nodes": N, "pipes": N, "dt": x, "endTime": x,
///                 "startTime": x, "reportEvery": N, "adaptive": bool,
///                 "energy": bool },
///     "status": { "frames": N, "steps": N, "finalTime": x,
///                 "completed": bool },
///     "series": { "<name>": <table>, ... },
///     "events": { "<name>": <table>, ... }     // only when non-empty
///   }
///
/// `meta.adaptive` is the 5.68 / 5.303 adaptive-stepping switch (cfl / dpMax /
/// massFactor > 0); `meta.energy` is the J4 energy block (node `T` readout).
/// `status.frames` counts the reported frames (the initial t = start frame
/// included), `status.steps` the committed steps, `status.finalTime` the clock
/// of the last frame. The document is written when the march reaches its
/// normal end; an aborted march (non-finite residual) writes no file.
///
/// TABLE (the same envelope 5.730 uses for every table):
///
///   { "kind": "chuanflow-results-table", "version": 1,
///     "columns": [ { "key": "...", "label": "...", "unit": "..." }, ... ],
///     "rows":    [ { "<key>": value, ... }, ... ] }
///
/// Every `series` table is LONG format: its first column is the frame clock
/// `t` [s], so one row is one (frame, entity) record and the row order is the
/// frame order the app emitted. Rows mirror the printed readout lines one to
/// one. A cell whose readout does not exist on that row (no `energy{}` block,
/// a pipe without a wellbore element, a `ctrl` line without a cascade
/// `sent`) is JSON `null` -- never a made-up zero.
///
/// ALWAYS PRESENT `series` (even with zero rows):
///
///   nodes     t, node, p [Pa], alpha [-], hydrate [-], T [K] (null when no
///             energy{} block)                         == `node <name> ...`
///   pipes     t, pipe, q [m3/s], dpConv [Pa] (5.70 convective account, null
///             unless the pipe declares betaIn != betaOut), staticHold (bool,
///             null unless the pipe declares a yield threshold), sssvK,
///             sssvSealed (bool), chokeK, espSpeed, espHead [m] (null unless
///             the pipe carries that E7a element)      == `pipe <name> ...`
///   volumes   t, node, volume [m3], hol, behyd, al    == `volumeOut ...`
///   branches  t, pipe, dpbr [Pa], dpfbr [Pa], dpgbr [Pa], dpabr [Pa],
///             meanptbrct [Pa], totrho [kg/m3], totmass [kg]
///                                                       == `branchOut ...`
///   global    t, rmlgt [kg], rmtot0 [kg], rmdel, absMassErr [kg],
///             relMassErr, nintgr, volgbl, ht [s]         == `globalOut ...`
///
/// OPTIONAL `series` (present only when the case declares the family, so at
/// least one row exists):
///
///   reservoir      t, name, node, q [m3/s], gasq [m3/s], vol [m3],
///                  gasvol [m3], ub (bool), dp [Pa], killmud [kg/m3],
///                  sidpp [Pa]                          == `reservoir ...`
///   reservoirDep   t, name, pressure [Pa], storage [m3/Pa], produced [m3]
///                                                        == `reservoirDep ...`
///   station        t, name, node, level [m], vliq [m3], vgas [m3],
///                  qliq [m3/s], qgas [m3/s], qcarry [m3/s], cumliq [m3],
///                  cumgas [m3], cumcarry [m3], trip (bool), alarm (bool)
///                                                        == `station ...`
///   stationMach    t, name, pipe, kind ("pump"|"compressor"), units,
///                  speed, rise [Pa], recycle [m3/s], surge (bool),
///                  sealed (bool)                         == `stationMach ...`
///   annulus        t, name, seg, z [m], alphaG, vM [m/s], p [Pa], T [K],
///                  dpf [Pa]                              == `annulus ...`
///   bop            t, name, pos, kv, q [m3/s], pTop [Pa] == `bop ...`
///   pig            t, pipe, x [m], v [m/s], front [m], out [m],
///                  arrived (bool)                        == `pig ...`
///   pigOut         t, pipe, zpig [m], zzpig [m], upig [m/s],
///                  upigavrg [m/s], remdist [m], remtime [s],
///                  tlaunched [s], status, mass [kg], dp [Pa], dyn (bool)
///                                                        == `pigOut ...`
///   tracerAge      t, pipe, slot, age [s]                == `tracerAge ...`
///   tracerOut      t, pipe, slot, species, conc, age [s], mass [kg],
///                  rate [kg/s]                           == `tracerOut ...`
///   ctrl           t, pipe, opening, tripped (bool), sent (null unless the
///                  controller is a 5b cascade), selected ("high"|"low", null
///                  unless it is a selector)              == `ctrl ...`
///   ctrlOut        t, pipe, measvar, pmcas, setpvar, errvar, intgvar,
///                  saturated (bool), ratelimited (bool), activated (bool),
///                  mode                                   == `ctrlOut ...`
///   valveOut       t, pipe, kv, gvalve [kg/s], valvdp [Pa], uvalve [m/s],
///                  pvalve [Pa], arch [m2]                 == `valveOut ...`
///   leakOut        t, pipe, lmlkg [kg], gtleak [kg/s], qtleak [m3/s],
///                  ptleak [Pa], wlleak [kg/(s m2)]        == `leakOut ...`
///   pumpOut        t, pipe, pumpspeed, pumphead [m], pumpdp [Pa],
///                  pumpqt [m3/s], pumpgt [kg/s], pumphp [W]
///                                                        == `pumpOut ...`
///   wellOut        t, name, node, ptres [Pa], gtwell [kg/s],
///                  cggwell [kg/s], glwell [kg/s]          == `wellOut ...`
///   nodeOut        t, name, node, ptbou [Pa], gtbou [kg/s], ggbou [kg/s],
///                  glthlbou [kg/s], dggdpb [kg/(s Pa)],
///                  dglthldpb [kg/(s Pa)], dpbdgg [Pa s/kg],
///                  dpbdglthl [Pa s/kg]                    == `nodeOut ...`
///   sourceOut      t, src, node, q [m3/s], gtsour [kg/s], glsour [kg/s],
///                  cggsour [kg/s], ptsour [Pa]            == `sourceOut ...`
///   netControl     t, name, meas, setpoint, error, opening
///                                                        == `netControl ...`
///
/// `events` (journals, one row per event -- `t` is the EVENT clock, not a
/// frame clock; the object is present only when a journal recorded something):
///
///   pigArrivals    t, pipe, x [m], v [m/s], front [m], out [m]
///                                                        == `pigEvent ...`
///   shutIn         t, kind, name, phase, value           == `event ...`
///
/// Non-finite numbers serialize as JSON null; everything else is a JSON number
/// with 17 significant digits. Strings are JSON-escaped.
#include <cmath>
#include <fstream>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include "cf/common/Error.h"
#include "cf/1d/ResultJson.h"

namespace cf::resultjson
{
/// One JSON cell: null, a number (non-finite -> null), a string or a bool.
struct TransientCell
{
    enum class Kind { Null, Number, Text, Bool };
    Kind kind = Kind::Null;
    double number = 0.0;
    bool boolean = false;
    std::string text;
};

inline TransientCell tNull() { return TransientCell{}; }

inline TransientCell tNum(double v)
{
    TransientCell c;
    if (std::isfinite(v))
    {
        c.kind = TransientCell::Kind::Number;
        c.number = v;
    }
    return c;
}

inline TransientCell tText(const std::string& s)
{
    TransientCell c;
    c.kind = TransientCell::Kind::Text;
    c.text = s;
    return c;
}

inline TransientCell tBool(bool b)
{
    TransientCell c;
    c.kind = TransientCell::Kind::Bool;
    c.boolean = b;
    return c;
}

struct TransientColumn
{
    std::string key;
    std::string label;
    std::string unit;
};

inline TransientColumn tCol(const std::string& key, const std::string& label,
                            const std::string& unit)
{
    return TransientColumn{key, label, unit};
}

struct TransientTable
{
    std::string name;
    bool always = false; // written even with zero rows
    bool event = false;  // lives in "events" instead of "series"
    std::vector<TransientColumn> columns;
    std::vector<std::vector<TransientCell>> rows;
};

/// Write one table envelope (5.730's `chuanflow-results-table` shape) at the
/// series/events indent. Shared by the 5.732 transient document and the 5.733
/// two-fluid document, whose table shape is the same contract.
inline void writeResultTable(std::ostringstream& os, const TransientTable& t)
{
    os << "    " << jsonString(t.name) << ": {\n";
    os << "      \"kind\": \"chuanflow-results-table\",\n";
    os << "      \"version\": 1,\n";
    os << "      \"columns\": [\n";
    for (std::size_t c = 0; c < t.columns.size(); ++c)
    {
        os << "        { \"key\": " << jsonString(t.columns[c].key)
           << ", \"label\": " << jsonString(t.columns[c].label)
           << ", \"unit\": " << jsonString(t.columns[c].unit) << " }"
           << (c + 1 < t.columns.size() ? "," : "") << "\n";
    }
    os << "      ],\n";
    os << "      \"rows\": [";
    for (std::size_t r = 0; r < t.rows.size(); ++r)
    {
        const std::vector<TransientCell>& row = t.rows[r];
        os << (r == 0 ? "\n" : ",\n");
        os << "        { ";
        for (std::size_t c = 0; c < row.size(); ++c)
        {
            if (c > 0) os << ", ";
            os << jsonString(t.columns[c].key) << ": ";
            const TransientCell& cell = row[c];
            switch (cell.kind)
            {
            case TransientCell::Kind::Number: os << jsonNumber(cell.number); break;
            case TransientCell::Kind::Text:   os << jsonString(cell.text); break;
            case TransientCell::Kind::Bool:   os << jsonBool(cell.boolean); break;
            default:                          os << "null"; break;
            }
        }
        os << " }";
    }
    os << (t.rows.empty() ? "]\n" : "\n      ]\n");
    os << "    }";
}

/// Accumulates the transient result document during the march and writes it
/// once at the end. The app declares the column schema up front and records
/// one row per reported readout; the writer keeps the declaration order, so a
/// document is a pure function of the recorded rows (byte-deterministic).
class TransientResultDoc
{
public:
    struct Meta
    {
        int nodes = 0;
        int pipes = 0;
        double dt = 0;
        double endTime = 0;
        double startTime = 0;
        int reportEvery = 1;
        bool adaptive = false;
        bool energy = false;
    };
    struct Status
    {
        long long frames = 0;
        long long steps = 0;
        double finalTime = 0;
        bool completed = false;
    };
    Meta meta;
    Status status;

    void declare(const std::string& name, bool always, bool event,
                 const std::vector<TransientColumn>& columns)
    {
        TransientTable t;
        t.name = name;
        t.always = always;
        t.event = event;
        t.columns = columns;
        tables_.push_back(std::move(t));
    }

    void addRow(const std::string& name,
                const std::vector<TransientCell>& cells)
    {
        for (TransientTable& t : tables_)
        {
            if (t.name != name) continue;
            if (cells.size() != t.columns.size())
                cfFatal("transient result json: series '" + name + "' row has "
                        + std::to_string(cells.size()) + " cells, expected "
                        + std::to_string(t.columns.size()));
            t.rows.push_back(cells);
            return;
        }
        cfFatal("transient result json: row for undeclared series '" + name
                + "'");
    }

    std::string document() const
    {
        std::ostringstream os;
        os << "{\n";
        os << "  \"kind\": \"chuanflow-transient-result\",\n";
        os << "  \"version\": 1,\n";
        os << "  \"meta\": {\n";
        os << "    \"kernel\": \"chflow-1d-transient\",\n";
        os << "    \"unitSystem\": \"SI\",\n";
        os << "    \"nodes\": " << meta.nodes << ",\n";
        os << "    \"pipes\": " << meta.pipes << ",\n";
        os << "    \"dt\": " << jsonNumber(meta.dt) << ",\n";
        os << "    \"endTime\": " << jsonNumber(meta.endTime) << ",\n";
        os << "    \"startTime\": " << jsonNumber(meta.startTime) << ",\n";
        os << "    \"reportEvery\": " << meta.reportEvery << ",\n";
        os << "    \"adaptive\": " << jsonBool(meta.adaptive) << ",\n";
        os << "    \"energy\": " << jsonBool(meta.energy) << "\n";
        os << "  },\n";
        os << "  \"status\": {\n";
        os << "    \"frames\": " << status.frames << ",\n";
        os << "    \"steps\": " << status.steps << ",\n";
        os << "    \"finalTime\": " << jsonNumber(status.finalTime) << ",\n";
        os << "    \"completed\": " << jsonBool(status.completed) << "\n";
        os << "  },\n";

        // ---- series -------------------------------------------------------
        os << "  \"series\": {";
        bool first = true;
        for (const TransientTable& t : tables_)
        {
            if (t.event) continue;
            if (!t.always && t.rows.empty()) continue;
            os << (first ? "\n" : ",\n");
            first = false;
            writeTable(os, t);
        }
        os << (first ? "}" : "\n  }");

        // ---- events -------------------------------------------------------
        bool anyEvent = false;
        for (const TransientTable& t : tables_)
            if (t.event && !t.rows.empty()) anyEvent = true;
        if (anyEvent)
        {
            os << ",\n  \"events\": {";
            bool firstEv = true;
            for (const TransientTable& t : tables_)
            {
                if (!t.event || t.rows.empty()) continue;
                os << (firstEv ? "\n" : ",\n");
                firstEv = false;
                writeTable(os, t);
            }
            os << "\n  }";
        }
        os << "\n}\n";
        return os.str();
    }

    /// Write the document to `path` (same contract as 5.730: a declared output
    /// file that cannot be written is refused loud, never silently skipped).
    void write(const std::string& path) const
    {
        const std::string doc = document();
        std::ofstream out(path, std::ios::binary | std::ios::trunc);
        if (!out)
            cfFatal("1d result json: cannot open '" + path + "' for writing");
        out.write(doc.data(), static_cast<std::streamsize>(doc.size()));
        if (!out) cfFatal("1d result json: write failed on '" + path + "'");
    }

private:
    std::vector<TransientTable> tables_;

    static void writeTable(std::ostringstream& os, const TransientTable& t)
    {
        writeResultTable(os, t);
    }
};
} // namespace cf::resultjson

#endif // CF_1D_TRANSIENT_RESULT_JSON_H
