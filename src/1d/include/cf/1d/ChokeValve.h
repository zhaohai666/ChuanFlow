#pragma once

#include <string>

namespace cf
{

/// 5.281: the choke valve family -- the wellhead restriction whose duty is
/// the flow it passes and whose critical-flow transition point is a closed
/// form, not a table.
///
/// A choke is the pressure-dropping element in its purest form: no moving
/// parts, a fixed bore, and two regimes separated by a line the algebra
/// itself draws. Both members of the family price the mass flux through
/// the bore from the upstream state and the differential, and both have a
/// downstream pressure below which the flux stops answering -- the
/// critical point.
///
/// GAS service: the isentropic nozzle, the same flux the gas-lift port
/// carries in 5.89. With r = p_down / p_up,
///     G(r) = Cd A sqrt( 2 rho_up p_up k/(k-1)
///                        [ r^(2/k) - r^((k+1)/k) ] ),
/// whose bracket's own maximum sits at the critical ratio
///     r* = (2/(k+1))^(k/(k-1))
/// -- differentiating the bracket gives 2 r^((1-k)/k) = k+1, the textbook
/// 0.528 at k = 1.4. At or below r* the throat is sonic, the flux pins at
/// G(r*), and the downstream pressure is no longer felt: that is the
/// choke's whole working principle, and the transition point is the
/// closed form the checker re-derives.
///
/// LIQUID service: Bernoulli through the bore,
///     G = Cd A sqrt( 2 rho (p_up - p_down) ),
/// until the downstream pressure reaches the fluid's vapour pressure.
/// Below it the flow flashes at the throat: the throat pressure cannot
/// fall under the vapour pressure, so the differential the bore can spend
/// is capped at (p_up - p_vap) and the flux pins there. The transition
/// point is p* = p_vap -- again a closed form, and the reason a flowing
/// well's choke reading stops responding to the separator pressure once
/// the line downstream flashes.
///
/// All pressures ABSOLUTE. A back pressure above the upstream pressure
/// passes nothing (the choke is not a pump); negative pressures are
/// refused.
struct ChokeValve
{
    bool gas = false;            // the phase arm: gas nozzle vs liquid bore
    double area = 0;             // m2, the choke bore
    double dischargeCoeff = 0;   // Cd, in (0,1]
    double upstreamPressure = 0; // Pa abs
    double downstreamPressure = 0; // Pa abs, >= 0
    double density = 0;          // kg/m3, the upstream density
    double kappa = 0;            // gas only: cp/cv > 1
    double vaporPressure = 0;    // liquid only: Pa abs, in [0, p_up)
};

struct ChokeValveFlow
{
    double massRate = 0;                    // kg/s
    double pressureRatio = 0;               // p_down / p_up
    double criticalDownstreamPressure = 0;  // the transition point p*
    bool choked = false;                    // p_down <= p*
};

ChokeValveFlow chokeValveSolve(const ChokeValve& v);

/// 5.281 extension: the two-phase critical-flow choke family.
///
/// The vendor's choke model dispatches the liquid rate through a wellhead
/// choke on a THEORY string -- the choke theory chain names
/// ASHFORD/ASHFORDT/POETBECK/OMANA/GILBERT/ROS/BAXENDELL/ACHONG/
/// PILEHVARI/API11V2 -- and the Gilbert-family constants
/// are held verbatim: C = {10.0, 17.4, 9.56, 3.82, 46.67}, m = {0.546, 0.5, 0.546,
/// 0.65, 0.313}, n = {1.89, 2.0, 1.93, 1.88, 2.11}. Those are the published
/// Gilbert-family table (Guo et al., Petroleum Engineering Handbook,
/// eq. Pwh = C R^m q_L / s^n), so the family is
///     q_L = p_up * s^n / (C * GLR^m)
/// with q_L the liquid rate in stb/d, p_up the upstream (wellhead)
/// pressure in psia, s the choke size in 64ths of an inch and GLR the
/// producing gas-liquid ratio in scf/stb -- critical flow only, valid
/// when the downstream pressure sits at or below roughly p_up/1.7.
/// The API here takes SI and converts; the checker re-derives in field
/// units.
struct TwoPhaseChoke
{
    enum class Model { gilbert, ros, baxendell, achong, pilehvari };

    Model model = Model::gilbert;
    double upstreamPressure = 0; // Pa abs
    double diameter = 0;         // m, choke bore
    double gasLiquidRatio = 0;   // m3 gas / m3 liquid, both at surface
};

/// Liquid rate through the choke at critical flow, m3/s.
double twoPhaseChokeLiquidRate(const TwoPhaseChoke& c);

/// Parse a theory name ("gilbert", "ros", ...). Returns false if unknown.
bool twoPhaseChokeParseModel(const std::string& name, TwoPhaseChoke::Model& out);

/// 5.281 extension: the API choke theories (API 14B / API 11V2).
///
/// The vendor's choke model routes the choke-size theories through
/// the vendor choke flow routine, whose default discharge
/// coefficients are: 0.90 for the API14B gas nozzle, 0.85 for the
/// API14B liquid bore, 0.67 for API11V2. The gas arm of API14B is the plain isentropic nozzle --
/// first-prices the rate from p1, T1, Z1, gamma_g and k, the same form the
/// Guo et al. wellbore-flow chapter carries -- while API11V2 guards the
/// k = 1 limit of the critical ratio: the critical-ratio routine branches
/// on |k-1| < 0.001 and uses the Taylor limit
///     r* = exp(-0.5 - 0.375*(k-1))     (k -> 1)
/// of (2/(k+1))^(k/(k-1)) there (0.5 / 0.375 /
/// 2.0), the ANSI/API RP 11V2 nozzle behaviour around k = 1. The liquid
/// arm is the orifice equation in field units,
///     q_liq [bbl/d] = 8074 * Cd * d[in]^2 * sqrt(dp[psi] / rho[lb/ft3]),
/// the 8074 being the unit conversion of sqrt(2/g_c) through in^2, psi and
/// bbl/d (re-derived by the checker to 1e-9).
///
/// All pressures ABSOLUTE. The rate returned is a surface-volume rate for
/// gas (m3/s at standard conditions) and a downflow liquid volume rate
/// (m3/s) for liquid. A back pressure at or above the upstream pressure
/// passes nothing.
struct ApiChoke
{
    enum class Theory { api14b, api11v2 };

    Theory theory = Theory::api14b;
    bool gas = false;               // gas nozzle vs liquid bore
    double diameter = 0;            // m, the choke bean bore
    double upstreamPressure = 0;    // Pa abs
    double downstreamPressure = 0;  // Pa abs, >= 0
    double upstreamTemperature = 0; // K, gas only
    double gasSpecificGravity = 0;  // gamma_g (air = 1), gas only
    double compressibility = 1.0;   // Z1 at upstream, gas only
    double kappa = 1.3;             // k = cp/cv, gas only
    double liquidDensity = 0;       // kg/m3, liquid only
    double dischargeCoeff = 0;      // 0 => theory default (0.90/0.85/0.67)
};

struct ApiChokeFlow
{
    double rate = 0;                      // gas: m3/s at surface; liquid: m3/s
    bool choked = false;                  // p_down <= p*
    double criticalDownstreamPressure = 0; // the transition point p*
};

/// Solve the API choke for the given theory and phase arm.
ApiChokeFlow apiChokeSolve(const ApiChoke& v);

/// Parse a theory name ("api14b", "api11v2"). Returns false if unknown.
bool apiChokeParseTheory(const std::string& name, ApiChoke::Theory& out);

} // namespace cf
