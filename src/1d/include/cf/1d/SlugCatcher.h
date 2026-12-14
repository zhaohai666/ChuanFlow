#pragma once

#include <string>
#include <vector>

namespace cf
{

/// 5.465 (SC): a slug-catcher VOLUME DESIGN law. Unlike the P10 separator
/// (5.156), which allocates the two outlet streams of a feed, this element
/// sizes the vessel / finger bundle that must absorb an arriving slug train
/// and pass the arriving gas and liquid without carry-over or blow-by. It is a
/// post-solve design layer: it reads the network's own pooled dip inventory
/// and solved in-situ rates and densities, and writes no hydraulic equation.
///
/// Three criteria are priced together and reported side by side; the one that
/// sets the geometry is `governing`:
///
///   (a) residence / degassing:  V_ret = Q_L . t_res
///       - the liquid holdup that lets entrained bubbles leave the stream.
///   (b) surge inventory: the dynamic balance of JPT 2014
///       (Sizing Gas/Liquid Horizontal Separators Handling Nonstable
///       Multiphase Streams), Eq. (1):
///         V^{j+1} = max(0, V^j + V_in^{j+1} - V_in^j - q_drain . dt_j)
///       design surge = f_s . max_j V^j. A simplified inventory
///         V_simple = V_slug - q_drain . t_slug + V_buffer
///       is reported beside the recurrence peak when t_slug is declared, so
///       the two estimates can be read together rather than the cheap one
///       quietly replacing the tracked one.
///   (c) gas capacity: Souders & Brown (I&EC 26, 1934, pp. 98-103)
///         v_max = K . sqrt((rho_L - rho_G) / rho_G),
///         A_G,min = Q_G / v_max,
///       from which the vessel diameter or the finger count follows.
///
/// Declared-but-uncertain coefficients are NOT given hidden defaults: the
/// residence time t_res (API Spec 12J / GB 50350-2015 / Svrcek-Monnery /
/// GPSA ranges disagree - see evidence dossier sec. 6.1), the S-B K factor
/// (GPSA pressure table / Trimeric LRGCC 2022 / Sepco / ChemProCal disagree),
/// the surge factor f_s (1.20-1.30 engineering range vs SPE 25% minimum)
/// and the fill fraction must each come from the case. Missing physical
/// state (densities, rates), a non-separating density pair, or a non-positive
/// coefficient is refused loudly: the design must not pretend an under-specified
/// stream has been sized.
struct SlugArrival
{
    double t = 0;      // s, arrival time in the declared train
    double volume = 0; // m3, liquid pooled in this arrival
};

struct SlugCatcherInput
{
    // Arriving stream, in-situ at the catcher operating conditions.
    double qL = 0;       // m3/s liquid
    double qG = 0;       // m3/s gas
    double rhoL = 0;     // kg/m3
    double rhoG = 0;     // kg/m3

    // Criterion (a): residence time. 0 turns the residence criterion off;
    // it cannot be on without a positive declared value.
    double residenceTimeS = 0;

    // Criterion (b): surge. f_s multiplies the recurrence peak; the train
    // lists the pooled arrivals (network dips or a declared slug train).
    double surgeFactorFs = 0;
    std::vector<SlugArrival> train;

    // Criterion (c): Souders-Brown K, m/s.
    double separationK = 0;

    // Drainage and inventory.
    double drainRate = 0;     // q_drain, m3/s
    double bufferVolume = 0;  // V_buffer, m3, normal-operation inventory

    // Simplified inventory estimate (reported beside the recurrence only).
    double slugVolume = 0;     // V_slug, m3
    double slugDurationS = 0;  // t_slug, s

    // Geometry declaration.
    std::string type = "vessel"; // vessel | finger
    double maxFillFraction = 0;  // f_fill, liquid shell fraction (<= 0.75 for
                                 // fingers per industry practice; source
                                 // dossier sec. 6.2-9)
    double vesselLength = 0;     // m, vessel shell length
    double fingerCount = 0;      // n, declared finger bundle (0 = derive)
    double fingerLength = 0;     // m, finger length
    double fingerDiameter = 0;   // m, finger bore diameter
};

struct SlugCatcherSolution
{
    // Criterion (a)
    bool residenceOn = false;
    double vRet = 0;        // m3, Q_L . t_res

    // Criterion (b)
    bool surgeOn = false;
    double surgePeak = 0;   // m3, recurrence maximum before f_s
    double vSurge = 0;      // m3, f_s . surgePeak
    bool simpleOn = false;
    double vSimple = 0;     // m3, simplified inventory estimate
    double simpleDelta = 0; // m3, vSurge - vSimple

    // Criterion (c)
    double vMax = 0;        // m/s, S-B allowable gas velocity
    double aGasMin = 0;     // m2, required gas cross-section

    // Checks
    bool drainOk = false;    // q_drain >= Q_L, else liquid level climbs to overflow
    double vLiquid = 0;      // m3, max(V_ret, V_surge) the liquid shell must hold

    // Geometry
    std::string governing;   // residence | surge | gas
    std::string type = "vessel";
    double vesselD = 0;     // m
    double vesselL = 0;     // m
    double fingerN = 0;      // required fingers
    double fingerL = 0;      // m
    double fingerD = 0;      // m
    double fingerLiquidCapacity = 0; // m3, declared/required bundle liquid hold
};

/// Price one slug catcher. Every out-of-envelope declaration throws via
/// cfFatal; nothing here iterates or reads the network.
SlugCatcherSolution slugCatcherSolve(const SlugCatcherInput& in);

} // namespace cf
