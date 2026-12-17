#pragma once

#include "cf/pvt/BlackOil.h"

namespace cf
{

/// P10 (5.156): a single-stage black-oil separator as a 1D steady point
/// element -- the same physics the pvt cascade app (M6) prices, read at the
/// separator's own (p, T) and reported as the two outlet STREAMS of a feed
/// whose stock-tank oil rate is imposed. It is not a network row: a separator
/// takes one inlet and gives two outlets at (almost) one pressure, which the
/// two-node pipe model of §5.140 cannot carry, so it lives beside the jet
/// pump and the plunger gas lift as a closed-form element the solver reports
/// and never iterates on.
///
/// The allocation is component-wise and exact by construction. Per sm3 of
/// stock-tank oil the feed carries oilDensityStd kg of oil, gorStd sm3 of gas
/// at standard conditions and, at waterCut w, w/(1-w) sm3 of water. Flashing
/// the stream at (p, T) through the shipped evaluateBlackOil leaves rs sm3 of
/// gas still dissolved; the rest, gorStd - rs, is liberated. The liquid
/// outlet therefore holds oil + dissolved gas + water, the gas outlet holds
/// the liberated gas, and an imperfect machine (efficiency < 1) carries
/// (1 - efficiency) of the condensable mass into the gas outlet as entrained
/// liquid. Both outlets leave at p - dP: the drop prices the internals and is
/// reported, not marched.
///
/// Declared simplifications, all of them the point of the element rather
/// than accidents: one stage at one (p, T) (the cascade app owns multi-stage
/// pressure letdown); the liberated gas and the liquid share the stage
/// pressure (no flash-drum elevation); entrainment is a mass split, not a
/// droplet-size statement; the water is at its declared std density (the
/// black-oil layer books water incompressible).
struct SeparatorSolution
{
    double pressure = 0;            // Pa, stage pressure
    double temperature = 0;         // K, stage temperature
    double efficiency = 1;          // liquid recovery in [0,1]
    double outletPressure = 0;      // Pa, both outlets: pressure - dP
    double rs = 0;                  // sm3/sm3 solution GOR of the outlet liquid
    double gasLiberated = 0;        // sm3/sm3 free gas at standard conditions
    double bo = 1;                  // rm3/sm3 oil FVF at stage p,T
    double bg = 1;                  // rm3/sm3 free-gas FVF at stage p,T
    double z = 1;                   // gas deviation factor (DAK) at stage p,T
    double rhoGasStd = 0;           // kg/sm3 gas at standard conditions
    double feedMassRate = 0;        // kg/s in
    double liquidMassRateIdeal = 0; // kg/s condensables at efficiency = 1
    double entrainedMassRate = 0;   // kg/s (1-eff) of the condensables
    double liquidMassRate = 0;      // kg/s the liquid outlet actually carries
    double gasMassRate = 0;         // kg/s liberated gas + entrainment
    double closure = 0;             // kg/s liquid + gas - feed (0 by design)
};

/// Price one separator stage. Every input is a declared number; nothing here
/// iterates. Out-of-envelope declarations are refused loudly: a feed rate
/// that is not positive has no outlet stream, a stage pressure or
/// temperature that is not positive cannot flash anything, an efficiency
/// outside [0,1] is not a recovery, and a negative dP would deliver the
/// outlets above the stage. The fluid itself is validated by the same
/// statements the pvt cascade makes (positive gasGravity and oilDensity,
/// non-negative gor, waterCut in [0,1)).
SeparatorSolution separatorSolve(const pvt::BlackOilFluid& fluid,
                                 double feedRateSm3PerS,
                                 double pressurePa,
                                 double temperatureK,
                                 double efficiency,
                                 double dPPa);

/// 5.502 (SURFDEEP): the three-phase (gas / oil / water) horizontal separator
/// as a sizing RATING at declared geometry: given a vessel diameter and
/// length, a total liquid level and an oil-water weir level (both as
/// fractions of the diameter from the bottom), and the internals reduced to
/// the three declarations that price them -- a Souders-Brown gas K factor,
/// an oil retention time and a water retention time -- the element reports
/// the gas, oil and water utilizations and which one governs.
///
/// The flash is the same black-oil one the single-stage separator uses at
/// the vessel (p, T): per sm3 of stock-tank oil the operating rates are
///     Q_o = bo,   Q_w = waterCut/(1-waterCut) (water FVF = 1),
///     Q_g = (gor - rs) bg,
/// and the liquid density is the operating-volume-weighted oil/water mix.
/// The circular-segment cross-sections give the gas area above the liquid
/// level and the oil band between the weir and the liquid level. The gas
/// limit is v_max = K sqrt((rho_L - rho_g)/rho_g); the residence times are
/// V = area * effectiveLength over each phase rate. A utilization is the
/// demand over the capacity (gas) or the required holdup over the available
/// holdup (oil, water); the vessel is OK when the largest is <= 1.
struct ThreePhaseSeparator
{
    double feedRateSm3PerS = 0;         // sm3/s stock-tank oil
    double pressurePa = 0;              // Pa abs
    double temperatureK = 0;            // K
    double diameter = 0;                // m, internal diameter
    double length = 0;                  // m, tangent-to-tangent
    double effectiveLengthFraction = 1; // in (0,1]: derates length for internals
    double liquidLevelFraction = 0;     // liquid height / D, in (0,1)
    double weirHeightFraction = 0;      // oil-water interface height / D
    double kFactor = 0;                 // Souders-Brown K, m/s, > 0
    double oilRetentionTime = 0;        // s, > 0
    double waterRetentionTime = 0;      // s, > 0
};

enum class ThreePhaseGoverning
{
    gas = 0,
    oil = 1,
    water = 2,
};

struct ThreePhaseSeparatorSolution
{
    double pressure = 0;
    double temperature = 0;
    double rs = 0;
    double bo = 1;
    double bg = 1;
    double z = 1;
    double rhoGasStd = 0;
    double rhoGas = 0;     // kg/m3 at (p,T)
    double rhoOil = 0;     // kg/m3 live oil at (p,T)
    double rhoLiquid = 0;  // kg/m3 operating oil/water volume mix
    double oilRate = 0;    // m3/s at (p,T)
    double waterRate = 0;  // m3/s at (p,T)
    double gasRate = 0;    // m3/s at (p,T)
    double oilRetentionTime = 0;   // s echo
    double waterRetentionTime = 0; // s echo
    double totalArea = 0;    // m2
    double liquidArea = 0;   // m2 below the liquid level
    double gasArea = 0;      // m2 above the liquid level
    double oilArea = 0;      // m2 oil band between weir and liquid level
    double waterArea = 0;    // m2 below the weir
    double effectiveLength = 0; // m
    double vaporVelocity = 0;   // m/s, Q_g / A_gas
    double vaporMax = 0;        // m/s, Souders-Brown limit
    double gasCapacity = 0;     // m3/s, vaporMax * A_gas
    double oilVolume = 0;       // m3 available
    double waterVolume = 0;     // m3 available
    double gasUtilization = 0;  // Q_g / gasCapacity
    double oilUtilization = 0;  // Q_o t_o / V_oil
    double waterUtilization = 0; // Q_w t_w / V_water
    double maxUtilization = 0;
    double oilResidence = 0;    // s, V_oil / Q_o
    double waterResidence = 0;  // s, V_water / Q_w
    ThreePhaseGoverning governing = ThreePhaseGoverning::gas;
    bool ok = false;
    double feedMassRate = 0;
    double liquidMassRate = 0;
    double gasMassRate = 0;
    double closure = 0;
};

/// Rate one three-phase separator at declared geometry. Refused loudly:
/// non-positive feed/pressure/temperature/diameter/length/K/retention times,
/// effectiveLengthFraction outside (0,1], levels outside their intervals
/// (weir below the liquid level and above the bottom), a fluid with no
/// waterCut in (0,1) (a three-phase separator needs a water stream), and a
/// liquid that is not heavier than the gas. A geometry that leaves any of
/// the three cross-sections empty is refused too.
ThreePhaseSeparatorSolution threePhaseSeparatorRate(
    const pvt::BlackOilFluid& fluid, const ThreePhaseSeparator& sep);

} // namespace cf
