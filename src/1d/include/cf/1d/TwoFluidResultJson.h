#ifndef CF_1D_TWOFLUID_RESULT_JSON_H
#define CF_1D_TWOFLUID_RESULT_JSON_H

/// 5.733 (TFJSON): the unified structured result document of the 1D two-fluid
/// app (`chflow-1d-twofluid`).
///
/// WHY: 5.730 (STDRES) gave the steady network app and 5.732 (TRJSON) the
/// transient network app one structured document the kernel writes itself.
/// The two-fluid app -- the mechanical two-phase/three-phase pipe solver with
/// its branch network mode -- still reported only as text: two distinct trace
/// shapes (the `network` branch prints `t <time> net`, `junction ...`,
/// `pipe ...`, `pnode ...`, `pcell ...`; the serial branch prints `t <time>
/// vm ... dp ...`, `node ...`, one `cell ...` line per section with ~67 gated
/// columns, and ~40 optional flow-assurance readout families). Every consumer
/// re-assembled its own object out of those lines. This header defines ONE
/// document the kernel writes itself, recorded from the same in-memory readout
/// structs/accessors the lines print from, so the numbers are the solved
/// numbers (17 significant digits, no wall-clock timestamp: two runs of one
/// case give byte-identical files).
///
/// The cell vocabulary, column vocabulary and `chuanflow-results-table`
/// envelope are shared verbatim with 5.732 (TransientResultJson.h); only the
/// envelope kind, the kernel name and the meta block differ.
///
/// ENVELOPE:
///
///   {
///     "kind": "chuanflow-twofluid-result",
///     "version": 1,
///     "meta":   { "kernel": "chflow-1d-twofluid", "unitSystem": "SI",
///                 "mode": "network" | "serial",
///                 "pipes": N, "sections": N, "junctions": N,
///                 "dt": x, "endTime": x, "reportEvery": N,
///                 "adaptive": bool },
///     "status": { "frames": N, "steps": N, "finalTime": x,
///                 "completed": bool },
///     "series": { "<name>": <table>, ... },
///     "events": { "<name>": <table>, ... }     // only when non-empty
///   }
///
/// `meta.mode` is the branch the case loaded: "network" when the case
/// declares a `network{}` block (the distributed branch network), "serial"
/// for the single-pipe march. `meta.pipes` is the number of declared pipe
/// geometries, `meta.sections` the total section count and `meta.junctions`
/// the network junction count (0 in serial mode). `meta.adaptive` is the
/// time block's 5.689 `cfl` switch. `status.frames` counts the reported
/// frames (the initial t = 0 frame included), `status.steps` the committed
/// steps and `status.finalTime` the clock of the last frame. The document is
/// written when the march reaches its normal end; an aborted march (solver
/// error / step-limit abort) writes no file.
///
/// TABLE (the 5.730/5.732 envelope):
///
///   { "kind": "chuanflow-results-table", "version": 1,
///     "columns": [ { "key": "...", "label": "...", "unit": "..." }, ... ],
///     "rows":    [ { "<key>": value, ... }, ... ] }
///
/// Every `series` table is LONG format: its first column is the frame clock
/// `t` [s], so one row is one (frame, entity) record and the row order is
/// the frame order the app emitted. Rows mirror the printed readout lines one
/// to one. A cell whose readout does not exist on that row (an undeclared
/// gated column, a section without a tabulated PVT state, the serial
/// `staticHold` row without a pipe name) is JSON `null` -- never a made-up
/// zero. Column keys are the printed token names, except the serial cell slip
/// column (printed `s`) which is keyed `slip`.
///
/// ALWAYS PRESENT `series` (even with zero rows):
///
///   both modes:
///   frames    t [s], vm [m/s], dp [Pa]       == `t <time> vm .. dp ..`
///             (network: the `t <time> net` frame header, vm/dp null)
///   network mode:
///   junction  t, junction, p [Pa], net [m3/s]           == `junction ...`
///   pipe      t, pipe, vm [m/s], dp [Pa]                == `pipe ...`
///   pnode     t, pipe, index, p [Pa]                    == `pnode ...`
///   pcell     t, pipe, cell, alpha, water, vsl [m/s], vsg [m/s],
///             T [K], htc [W/(m2 K)], p [Pa], h, wax, waxSat, dEff [m],
///             asph, scale, scaleSI, scaleRate, entr, inh, Teq [K],
///             dTsub [K]                                 == `pcell ...`
///   serial mode:
///   node      t, node, p [Pa]                           == `node ...`
///   cell      t, cell, alpha, water, vsl [m/s], vsg [m/s], T [K],
///             htc [W/(m2 K)], slip, zone, pA [Pa], pT [Pa], rhoA [kg/m3],
///             aA [m/s], p [Pa], h, wax, waxSat, frz, frzSat, frzSup,
///             dEff [m], blk [m], phi, asph, scale, scaleSI, scaleRate,
///             entr, inh, Teq [K], dTsub [K], muEff [Pa s], tauY [Pa],
///             tauE [Pa], solid, sand, bed, wallT [K], uG [m/s], uL [m/s],
///             kdtsub [K], hdep [m], wdep [m], wdrv, wT [K], sdep [m],
///             somg, sp [Pa], vcrit [m/s], wA, vW [m/s], vO [m/s], wS [m/s],
///             vwm [m/s], wdp [Pa/m], wfw [Pa/m], wvl [m/s], aO, aW, aG,
///             susp, sandbed, aPh, Tl [K], Tg [K], Tm [K], qpc [W/m],
///             gam [W/m]                                  == `cell ...`
///
/// CELL COMPANION `series` (the cell line's gated component/black-oil/PVT
/// blocks, split out so their keys never collide with the cell columns):
///
///   cellComposition   (serial; when composition{} is declared)
///   pcellComposition  (network; same columns, pipe column after t)
///       t, [pipe,] cell, comp,
///       [bO, bW, wV, wO, wA, bcl]    when threePhase true,
///       z0..z(N-1)                   one per declared component,
///       [rG [kg/m3], rL [kg/m3]]     when eos pengRobinson,
///       y0..y(N-1)                   gas mole fractions (eos),
///       gY0..gY(N-1)                 gas mass fractions (gasComposition)
///                                                     == `comp ...` block
///   cellBlackOil      (serial; when blackOil{} is declared)
///   pcellBlackOil     (network; same columns, pipe column after t)
///       t, [pipe,] cell, bo, rs, rL [kg/m3], rG [kg/m3], muL [Pa s],
///       muG [Pa s]                                    == `bo ...` block
///   cellTabPvt        (serial; sections of a tabulated fluidZones PVT zone)
///       t, cell, aPvt, mG [kg], pPvt [Pa], rGt [kg/m3], rLt [kg/m3],
///       muLt [Pa s], muGt [Pa s]                      == `aPvt ...` block
///     rows exist only for the cells whose `tp.on` holds (a mixed deck
///     reports only its tabulated sections).
///
/// OTHER OPTIONAL `series` (present only when at least one row exists):
///
///   staticHold      t, pipe (null in serial mode), hold (bool)
///                                                     == `static hold ...`
///   waterMom        t, vmOld [m/s], vmNew [m/s]       == `waterMom ...`
///   gasLift         t, cell, pt [Pa], pc [Pa], pvo [Pa], pvc [Pa],
///                   mdot [kg/s], cum [kg], open (bool), choked (bool)
///                                                     == `gasLift cell ...`
///   plug            t, max, mean, tau [Pa], budget [kg], failing
///                                                     == `plug max ...`
///   zoneTracking    t, mixMean, mixMax, liqInv [m3], gasInv [m3]
///                                                     == `zoneTracking ...`
///   zoneTrackingZone  t, zone, liq [m3], gas [m3], front [m]
///                                                     == `zoneTracking zone ...`
///   threePhase      t, aqueous, max, waterMax, balance == `threePhase ...`
///   plugTravel      t, count, moving                  == `plug travel ...`
///   plugLump        t, lump, front [m], vol [m3], dp [Pa], mob [Pa],
///                   mobile (bool), u [m/s], g [m3], d [m3], gsum [m3],
///                   dsum [m3], from                      == `plug lump ...`
///   stratified      t, live, sections, us [m/s], dpdz [Pa/m]
///                                                     == `stratified ...`
///   htcMap          t, cell, regime, pattern          == `htcMap ...`
///   satFlash        t, cell, bubble [K], dew [K]      == `satFlash ...`
///   fcp             t, cell, alpha, m [kg], T [K], uG [m/s], uL [m/s]
///                                                     == `fcp ...`
///   aunode          t, face, u [m/s]                  == `aunode ...`
///   face            t, face, F [m3/s], G [m3/s]       == `face ...`
///   fcpface         t, face, F [m3/s], G [m3/s], vm [m/s]
///                                                     == `fcpface ...`
///   face3           t, face, Fo [m3/s], Fw [m3/s], Fg [m3/s], vm [m/s]
///                                                     == `face3 ...`
///   sandclamp       t, vol [m3]                       == `sandclamp ...`
///   titration       t, V [m3], w                     == `titration ...`
///   slugstat        t, count, first [s], last [s], period [s],
///                   length [m], freq [1/s]            == `slugstat ...`
///   sandprod        t, rate [kg/s], maxSeg, cum [kg]  == `sandprod ...`
///   sandprodP       t, cell, p [Pa]                   == `sandprod ... p ...`
///   riskErosion     t, seg, vm [m/s], rhom [kg/m3], velim [m/s], ratio,
///                   over, exceeded (bool)             == `risk erosion ...`
///   riskHydrate     t, seg, p [Pa], T [K], Teq [K], dTsub [K], grade
///                                                     == `risk hydrate ...`
///   riskCorrosion   t, co2 [Pa], h2s [Pa], band, sour (bool)
///                                                     == `risk corrosion ...`
///   slugCount       t, count                          == `slug count ...`
///   slugbody        t, slug, rear [m], front [m], length [m],
///                   inv [m]                           == `slugbody ...`
///   slugtrackCount  t, count                          == `slugtrack count ...`
///   slugtrack       t, id, xR [m], xF [m], L [m], inv [m], uF [m/s],
///                   uR [m/s]              == `slugtrack <id> ... event NONE`
///   slugStats       t, gen, merge, out, meanVolume [m3], meanLength [m],
///                   freq [1/s]                        == `slugStats ...`
///   slugcap         t, id, xR [m], xF [m], L [m], inv [m], holdup [m],
///                   uF [m/s], uR [m/s], cap [m3], shed [m3]
///                                              == `slugcap <id> ... event NONE`
///   slugcapStats    t, live, init, merge, dissolve, out, meanLength [m],
///                   meanVolume [m3], meanHoldup [m], meanSpeed [m/s],
///                   cap [m3], shed [m3], freq [1/s], outVol [m3]
///                                                     == `slugcapStats ...`
///   purge           t, phase, x_wave [m], u_wave [m/s], cap [Pa],
///                   pbase [Pa], head [m], cycles, out [m3]
///                                                     == `purge ...` (state)
///   pig             t, x [m], v [m/s], holdupFront [m], outVol [m3],
///                   arrived (bool)                    == `pig ...` (state)
///   terrainCount    t, count                          == `terrain count ...`
///   terrainDip      t, dip, s [m], depth [m], len [m], inv [m3],
///                   cap [m3], fill, head [m], slugReady (bool)
///                                                     == `terrain dip ...`
///   terrainDeposits t, deposits                       == `terrain deposits ...`
///   terrainSlug     t, slug, front [m], vol [m3], from [m],
///                   [us, pcap [Pa], cfront]           when dynamicUs,
///                   [us, c0uM, uj, xv, cfront]        when migrate mechanistic,
///                   [pick, dep, af, uf, psum, dsum]   when exchange,
///                   active (bool)                     == `terrain slug ...`
///   thermal         t, qWall [W], qInlet [W]          == `thermal: ...`
///   phaseThermal    t, qPhase [W]                     == `phaseThermal: ...`
///   formation       t, qFar [W], qIntake [W], qStore [W], farRise
///                                                     == `formation: ...`
///   formationE1     t, e0p1, e1, e10, e50             == `formation e1: ...`
///   form            t, cell, layer, value             == `form <i> v0 v1 ...`
///     (the formation radial profile, long format: one row per (cell, layer))
///
/// `events` (journals, one row per event -- `t` is the EVENT clock, not a
/// frame clock; the object is present only when a journal recorded something):
///
///   slugtrackEvent  t, id, xR [m], xF [m], L [m], inv [m], uF [m/s],
///                   uR [m/s], event ("GEN"|"MERGE"|"OUT"), out [m3],
///                   duration [s]                     == `slugtrack <id> ...`
///     `out`/`duration` are null unless event == "OUT".
///   slugcapEvent    t, id, xR [m], xF [m], L [m], inv [m], holdup [m],
///                   uF [m/s], uR [m/s], cap [m3], shed [m3],
///                   event ("INIT"|"MERGE"|"OUT"|"DISSOLVE"), out [m3],
///                   duration [s]                    == `slugcap <id> ...`
///     `out` only for "OUT", `duration` for "OUT"/"DISSOLVE", else null.
///   purgeEvent      t, x_wave [m], head [m], cap [Pa],
///                   phase ("TRIGGER"|"COMPLETE"), cycle, out [m3],
///                   duration [s], period [s]        == `purge t ...` journal
///     `cycle`/`out`/`duration`/`period` only for "COMPLETE", else null.
///   pigArrivals     t, x [m], v [m/s], holdupFront [m], outVol [m3]
///                                                     == `pig t ... ARRIVE`
///
/// Non-finite numbers serialize as JSON null; everything else is a JSON number
/// with 17 significant digits. Strings are JSON-escaped.
#include <fstream>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include "cf/common/Error.h"
#include "cf/1d/ResultJson.h"
#include "cf/1d/TransientResultJson.h"

namespace cf::resultjson
{
/// Accumulates the two-fluid result document during the march and writes it
/// once at the end. The app declares the column schema up front and records
/// one row per reported readout; the writer keeps the declaration order, so a
/// document is a pure function of the recorded rows (byte-deterministic).
class TwoFluidResultDoc
{
public:
    struct Meta
    {
        std::string mode; // "network" | "serial"
        int pipes = 0;
        int sections = 0;
        int junctions = 0;
        double dt = 0;
        double endTime = 0;
        int reportEvery = 1;
        bool adaptive = false;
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
                cfFatal("twoFluid result json: series '" + name + "' row has "
                        + std::to_string(cells.size()) + " cells, expected "
                        + std::to_string(t.columns.size()));
            t.rows.push_back(cells);
            return;
        }
        cfFatal("twoFluid result json: row for undeclared series '" + name
                + "'");
    }

    std::string document() const
    {
        std::ostringstream os;
        os << "{\n";
        os << "  \"kind\": \"chuanflow-twofluid-result\",\n";
        os << "  \"version\": 1,\n";
        os << "  \"meta\": {\n";
        os << "    \"kernel\": \"chflow-1d-twofluid\",\n";
        os << "    \"unitSystem\": \"SI\",\n";
        os << "    \"mode\": " << jsonString(meta.mode) << ",\n";
        os << "    \"pipes\": " << meta.pipes << ",\n";
        os << "    \"sections\": " << meta.sections << ",\n";
        os << "    \"junctions\": " << meta.junctions << ",\n";
        os << "    \"dt\": " << jsonNumber(meta.dt) << ",\n";
        os << "    \"endTime\": " << jsonNumber(meta.endTime) << ",\n";
        os << "    \"reportEvery\": " << meta.reportEvery << ",\n";
        os << "    \"adaptive\": " << jsonBool(meta.adaptive) << "\n";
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
            writeResultTable(os, t);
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
                writeResultTable(os, t);
            }
            os << "\n  }";
        }
        os << "\n}\n";
        return os.str();
    }

    /// Write the document to `path` (same contract as 5.730/5.732: a declared
    /// output file that cannot be written is refused loud, never skipped).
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
};
} // namespace cf::resultjson

#endif // CF_1D_TWOFLUID_RESULT_JSON_H
