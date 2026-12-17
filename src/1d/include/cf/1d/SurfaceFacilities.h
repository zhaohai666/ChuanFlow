#pragma once

#include <vector>

namespace cf
{

/// 5.502 (SURFDEEP): surface-facility point elements that sit beside the P10
/// compressor (5.156) and the P10 separator (5.156) in the steady point-
/// element family. Each one is a closed-form rating of one operating point:
/// declared numbers in, reported numbers out, nothing marched and nothing
/// solved by iteration.

// ---- multi-stage compression with interstage cooling -----------------------
//
/// A staged centrifugal train of `stages` identical stages raising the gas
/// from suctionPressure to pressureRatio (overall). The pressure ratio is
/// split equally across the stages, r_s = PR^(1/N), which is the textbook
/// minimum-work split for identical stages at equal inlet temperature. Each
/// stage uses the same polytropic enthalpy integral the single-stage machine
/// of 5.156 prices:
///     h_i = Z R_spec T_in,i (k/(k-1)) (r_s^((k-1)/k) - 1),
///     T_out,i = T_in,i r_s^((k-1)/(k eta)),
/// with the mass rate fixed by the suction state, m = p1 q / (Z R_spec T1).
///
/// Between stages a cooler pulls the discharge temperature toward a declared
/// coolant temperature with a declared effectiveness eps in [0,1]:
///     T_in,i+1 = T_out,i - eps (T_out,i - T_cool).
/// eps = 1 is the ideal intercooler back to T_cool; eps = 0 is no cooling
/// (and the staged train then costs MORE than a single stage of the same
/// efficiency, because eta is charged once per stage). The last stage is not
/// followed by a cooler: temperatureOut is that stage's discharge.
struct MultiStageCompressor
{
    double stages = 0;               // count, a whole number >= 1
    double suctionPressure = 0;      // Pa abs
    double suctionTemperature = 0;   // K
    double rate = 0;                 // m3/s at suction
    double pressureRatio = 0;        // overall PR, > 1
    double polytropicEfficiency = 1; // per-stage eta in (0,1]
    double kappa = 0;                // cp/cv, > 1
    double specificGasConstant = 0;  // J/(kg K)
    double compressibility = 1;      // Z, suction and per-stage declared constant
    double coolerTemperature = 0;    // K, intercooler target (required for N > 1)
    double coolerEffectiveness = 1;  // eps in [0,1]
};

struct MultiStageStageSolution
{
    double pressureIn = 0;
    double pressureOut = 0;
    double temperatureIn = 0;
    double temperatureOut = 0;
    double head = 0;          // J/kg stage polytropic head
    double idealPower = 0;    // W, m h_i
    double shaftPower = 0;    // W, m h_i / eta
};

struct MultiStageCompressorSolution
{
    int stages = 0;
    double pressureRatio = 0; // overall
    double stageRatio = 0;    // r_s
    double pressureIn = 0;
    double pressureOut = 0;
    double temperatureIn = 0;
    double temperatureOut = 0; // last stage discharge (no aftercooler)
    double rate = 0;           // m3/s at suction (echo)
    double massRate = 0;       // kg/s
    double totalHead = 0;      // J/kg sum of stage heads
    double powerIdeal = 0;     // W
    double powerShaft = 0;     // W
    std::vector<MultiStageStageSolution> stageDetail;
};

/// Price one staged compressor train. Refused loudly: non-whole or < 1 stage
/// count, non-positive suction pressure/temperature/rate, overall PR <= 1,
/// eta outside (0,1], kappa <= 1, non-positive R_spec or Z, and for N > 1 a
/// non-positive cooler temperature or effectiveness outside [0,1].
MultiStageCompressorSolution multiStageCompressorSolve(
    const MultiStageCompressor& c);

// ---- anti-surge recycle control on a ratio curve --------------------------
//
/// A machine on the same quadratic ratio curve as the 5.156 compressor,
///     PR(q) = PR_shutoff - (PR_shutoff - PR_rated) (q / q_rated)^2,
/// with one minimum stable flow, the surge flow q_s = surgeFraction q_rated.
/// The process demands processRate; the anti-surge valve recycles discharge
/// gas back to suction whenever the process alone would fall below q_s:
///     q_process >= q_s :  q_machine = q_process,  recycle = 0,
///     q_process <  q_s :  q_machine = q_s,  recycle = q_s - q_process.
/// The machine always runs on its curve at q_machine: the ratio, discharge
/// pressure, head, mass rate and shaft power are priced at that flow, and
/// the surge margin (q_machine - q_s)/q_s is reported (zero while recycling).
/// The recycle is charged as suction-condition gas (no recycle cooler is
/// modelled here; the boundary says so), so the shaft power reflects the
/// recycled mass instead of the sold gas.
struct SurgeControl
{
    double ratedRate = 0;            // m3/s at suction where pressureRatio is quoted
    double pressureRatio = 0;        // PR at ratedRate, > 1
    double shutoffRatio = 0;         // PR at zero rate, >= pressureRatio
    double surgeFraction = 0;        // q_s / ratedRate, in (0,1]
    double processRate = 0;          // m3/s the process takes, >= 0
    double suctionPressure = 0;      // Pa abs
    double suctionTemperature = 0;   // K
    double polytropicEfficiency = 1; // eta in (0,1]
    double kappa = 0;                // > 1
    double specificGasConstant = 0;  // J/(kg K)
    double compressibility = 1;      // Z > 0
};

struct SurgeControlSolution
{
    bool recycling = false;
    double processRate = 0;   // echo
    double machineRate = 0;   // flow through the machine
    double recycleRate = 0;   // q_machine - q_process
    double surgeRate = 0;     // q_s
    double pressureRatio = 0; // curve value at q_machine
    double surgeMargin = 0;   // (q_machine - q_s)/q_s
    double pressureIn = 0;
    double pressureOut = 0;
    double temperatureIn = 0;
    double temperatureOut = 0;
    double massRate = 0;
    double head = 0;
    double powerIdeal = 0;
    double powerShaft = 0;
};

/// Price one anti-surge controlled operating point. Refused loudly: the
/// usual thermodynamic guards, non-positive ratedRate, PR <= 1, shutoff
/// below the rated ratio, surgeFraction outside (0,1], negative processRate,
/// and a machine flow past the curve's unity-ratio point.
SurgeControlSolution surgeControlSolve(const SurgeControl& c);

// ---- turboexpander ---------------------------------------------------------
//
/// A gas expander recovering work from a pressure letdown. The isentropic
/// endpoint follows the same exponent (k-1)/k as the compressor:
///     T2s = T1 (p2/p1)^((k-1)/k),
///     T2  = T1 - eta_s (T1 - T2s),
/// with cp = k R_spec / (k - 1), the specific work w = cp (T1 - T2), the
/// isentropic work w_s = cp (T1 - T2s) (so w = eta_s w_s), the mass rate
/// from the suction state, and the recovered power m w. The machine is a
/// valid expander only for 0 < p2 < p1: at or above p1 it is not a letdown.
struct Expander
{
    double suctionPressure = 0;      // Pa abs
    double dischargePressure = 0;    // Pa abs, in (0, suctionPressure)
    double suctionTemperature = 0;   // K
    double rate = 0;                 // m3/s at suction
    double isentropicEfficiency = 1; // eta_s in (0,1]
    double kappa = 0;                // > 1
    double specificGasConstant = 0;  // J/(kg K)
    double compressibility = 1;      // Z > 0
};

struct ExpanderSolution
{
    double pressureIn = 0;
    double pressureOut = 0;
    double temperatureIn = 0;
    double rate = 0;
    double pressureRatio = 0;          // p2 / p1
    double massRate = 0;
    double temperatureIsentropic = 0;  // T2s
    double temperatureOut = 0;         // T2
    double specificWorkIsentropic = 0; // J/kg
    double specificWork = 0;           // J/kg recovered
    double isentropicPower = 0;        // W
    double power = 0;                  // W recovered
};

/// Price one expander operating point. Refused loudly: the usual gas guards,
/// p2 not strictly between 0 and p1, and eta outside (0,1].
ExpanderSolution expanderSolve(const Expander& e);

// ---- fired heater ----------------------------------------------------------
//
/// A fired process heater as a closed energy balance at declared inlet
/// pressure: mass rate m = p q / (Z R_spec T1), process duty
///     Q = m cp (T2 - T1),
/// fired duty Q_f = Q / eta with the declared thermal efficiency eta. A
/// heater must raise temperature: T2 > T1 is required.
struct Heater
{
    double pressure = 0;          // Pa abs
    double temperatureIn = 0;     // K
    double temperatureOut = 0;    // K, > temperatureIn
    double rate = 0;              // m3/s at inlet
    double heatCapacity = 0;      // J/(kg K)
    double efficiency = 0;        // fired efficiency in (0,1]
    double specificGasConstant = 0;
    double compressibility = 1;
};

struct HeaterSolution
{
    double pressure = 0;
    double temperatureIn = 0;
    double temperatureOut = 0;
    double rate = 0;
    double massRate = 0;
    double processDuty = 0; // W into the process
    double firedDuty = 0;   // W fuel-side, processDuty / eta
    double efficiency = 0;
};

/// Price one heater duty. Refused loudly: non-positive p/T/rate/cp/R/Z,
/// efficiency outside (0,1], and an outlet not above the inlet.
HeaterSolution heaterSolve(const Heater& h);

// ---- cooler against an isothermal coolant (UA rating) ---------------------
//
/// A single-stream cooler rated on the effectiveness-NTU law the two-pass
/// exchanger of 5.477 already uses, with an isothermal coolant (coolant
/// heat-capacity rate -> infinity):
///     C = m cp,  NTU = UA / C,  eps = 1 - exp(-NTU),
///     Q = eps C (T1 - T_cool),  T2 = T1 - eps (T1 - T_cool).
/// UA = 0 is the identity (NTU = 0, eps = 0, T2 = T1, Q = 0). A cooler
/// cannot heat: T_cool <= T1 is required.
struct Cooler
{
    double pressure = 0;           // Pa abs
    double temperatureIn = 0;      // K
    double rate = 0;               // m3/s at inlet
    double heatCapacity = 0;       // J/(kg K)
    double ua = 0;                 // W/K, >= 0
    double coolantTemperature = 0; // K, > 0 and <= temperatureIn
    double specificGasConstant = 0;
    double compressibility = 1;
};

struct CoolerSolution
{
    double pressure = 0;
    double temperatureIn = 0;
    double temperatureOut = 0;
    double rate = 0;
    double massRate = 0;
    double capacityRate = 0; // C = m cp, W/K
    double ua = 0;
    double coolantTemperature = 0;
    double ntu = 0;
    double effectiveness = 0;
    double processDuty = 0; // W removed from the process
};

/// Price one cooler outlet. Refused loudly: non-positive p/T/rate/cp/R/Z,
/// non-positive coolant temperature, ua negative or non-finite, whose
///   coolant is hotter than the inlet (a cooler cannot heat), and an inlet
///   at or below the coolant temperature when UA > 0 (same statement).
CoolerSolution coolerSolve(const Cooler& c);

} // namespace cf
