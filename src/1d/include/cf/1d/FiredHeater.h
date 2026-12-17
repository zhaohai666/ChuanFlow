#pragma once

namespace cf
{

/// 5.512 (FIREDHEAT): fired-heater combustion side and radiant/convection
/// tube wall temperature at one steady operating point.
///
/// The heater is rated from an ultimate analysis of the fuel (mass
/// fractions carbon, hydrogen, sulfur, oxygen, nitrogen summing to 1), its
/// lower heating value and the declared excess air, stack temperature and
/// radiation loss; the process-side tube wall temperature follows from the
/// absorbed duty, the tube geometry and the inside film coefficient.
///
/// Combustion (per kg fuel, atomic masses C=12, H=1, S=32, O=16, N=28,
/// air 23.2 mass% O2 / 76.8 mass% N2, water product vapour):
///   n_C = C/12, n_H = H/1, n_S = S/32, n_O = O/16, n_N = N/28
///   O2_stoich = n_C + n_H/4 + n_S - n_O/2          [kmol O2 / kg fuel]
///   O2_actual = (1 + e) O2_stoich
///   air       = O2_actual * 32 / 0.232             [kg air / kg fuel]
///   products: CO2 = n_C, H2O = n_H/2, SO2 = n_S,
///             O2 = e O2_stoich, N2 = air * 0.768/28 + n_N
/// (0.232 O2 mass fraction gives the API 560 Annex G stoichiometric
/// methane ratio 17.24 kg air/kg fuel.)
///
/// Enthalpy increments use the NIST Chemistry WebBook (Chase 1998 JANAF)
/// Shomate polynomials for CO2, H2O, O2, N2 and SO2,
///   H(T) - H(298.15) = A t + B t^2/2 + C t^3/3 + D t^4/4 - E/t + F - H,
///   t = T/1000, kJ/mol.
/// Per kg fuel:
///   q_fuel = LHV,  q_air = sum over dry air species of n_i dh_i(T_air)
///   q_stack = sum over wet products of n_i dh_i(T_stack)
///   q_abs = q_fuel + q_air - q_stack - radiationLoss * q_fuel
///   efficiency = q_abs / q_fuel, stackLoss = q_stack/q_fuel,
///   airCredit = q_air/q_fuel.
/// Adiabatic flame temperature solves
///   sum n_i dh_i(T_ad) = q_fuel + q_air
/// by bracketed bisection on [298.15, 6000] K (no dissociation). The
/// declared stack temperature must exceed the air temperature and sit
/// below T_ad.
///
/// Tube wall (average flux on the OUTER tube area A_o = N_t pi do L):
///   q = Q_abs / A_o
///   inside film (per pass, total parallel flow area N_t pi di^2/4):
///   G = m / A_t, u = G/rho, Re = G di/mu, Pr = cp mu/k,
///   f = Colebrook-White Darcy factor at (Re, e_t/di),
///   Nu = 3.66 (Re <= 2300), otherwise Gnielinski (1976),
///   h_i = Nu k/di,  T_wall,in = T_bulk + q do/(di h_i)
///   wall conduction: T_wall,out = T_wall,in + q do ln(do/di)/(2 k_w)
/// (Fourier conduction through the cylindrical tube on the outer area
/// basis; the API 530 summary T_wall = T_fluid + q(1/h_i + t/k) is the
/// planar-thickness equivalent of the same two drops).
///
/// Refused loudly: negative fuel fractions or a sum other than 1 within
/// 1e-6, non-positive LHV/fuel rate, negative excess air, air temperature
/// below 298.15 K, stack temperature not above air temperature or above
/// T_ad, radiation loss outside [0,1), non-positive or inconsistent tube
/// geometry, non-whole tube count, negative roughness, non-positive
/// process properties/bulk temperature, a fuel with no combustible matter,
/// a non-positive absorbed duty, or an adiabatic flame temperature beyond
/// the 6000 K Shomate envelope.
struct FiredHeater
{
    // Fuel ultimate analysis, mass fractions summing to 1
    double carbon = 0;
    double hydrogen = 0;
    double sulfur = 0;
    double oxygen = 0;
    double nitrogen = 0;
    double lhv = 0;                    // kJ/kg fuel, > 0
    double excessAir = 0;              // fraction above stoichiometric O2
    double fuelRate = 0;               // kg/s

    // Air, stack and losses
    double airTemperature = 298.15;    // K, >= 298.15
    double stackTemperature = 0;       // K, > airTemperature
    double radiationLoss = 0.02;       // fraction of LHV, [0, 1)

    // Tube bundle and process stream
    double tubeOuterDiameter = 0;      // do, m
    double tubeInnerDiameter = 0;      // di, m, in (0, do)
    double tubeLength = 0;             // L, m
    double tubeCount = 0;              // N_t, whole number >= 1
    double wallConductivity = 0;       // k_w, W/(m K)
    double tubeRoughness = 0;          // e_t, m >= 0
    double processMassRate = 0;        // kg/s
    double processDensity = 0;         // kg/m3
    double processCp = 0;              // J/(kg K)
    double processViscosity = 0;       // Pa s
    double processConductivity = 0;    // W/(m K)
    double processBulkTemperature = 0; // K
};

struct FiredHeaterSolution
{
    // Combustion
    double stoichiometricO2 = 0;   // kmol O2/kg fuel
    double excessO2 = 0;           // kmol O2/kg fuel
    double stoichiometricAir = 0;  // kg air/kg fuel
    double actualAir = 0;          // kg air/kg fuel
    double co2 = 0;                // kmol/kg fuel
    double h2o = 0;                // kmol/kg fuel
    double so2 = 0;                // kmol/kg fuel
    double o2 = 0;                 // kmol/kg fuel
    double n2 = 0;                 // kmol/kg fuel
    double wetFlueGas = 0;         // kmol/kg fuel
    double dryFlueGas = 0;         // kmol/kg fuel
    double yCO2Dry = 0;            // dry mole fraction
    double yO2Dry = 0;             // dry mole fraction
    double ySO2Dry = 0;            // dry mole fraction
    double airSensible = 0;        // kJ/kg fuel above 298.15 K
    double stackSensible = 0;      // kJ/kg fuel above 298.15 K
    double airCredit = 0;          // airSensible / LHV
    double stackLoss = 0;          // stackSensible / LHV
    double radiationLossFraction = 0;
    double efficiency = 0;         // q_abs / LHV
    double heatInput = 0;          // W, fuelRate LHV
    double heatAbsorbed = 0;       // W
    double adiabaticFlameTemperature = 0; // K
    double stackTemperature = 0;   // K
    double airTemperature = 0;     // K

    // Tube wall
    double area = 0;               // A_o, m2
    double flowArea = 0;           // A_t, m2
    double massFlux = 0;           // G, kg/(m2 s)
    double velocity = 0;           // m/s
    double reynolds = 0;
    double prandtl = 0;
    double friction = 0;           // Darcy
    double nusselt = 0;
    double insideH = 0;            // W/(m2 K)
    double heatFlux = 0;           // W/m2, outer area
    double filmDrop = 0;           // K
    double wallDrop = 0;           // K
    double wallInnerTemperature = 0; // K
    double wallOuterTemperature = 0; // K
};

/// Rate one fired-heater operating point.
FiredHeaterSolution firedHeaterSolve(const FiredHeater& c);

} // namespace cf
