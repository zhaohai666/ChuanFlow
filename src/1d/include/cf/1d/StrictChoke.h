#pragma once

#include <string>

namespace cf
{

/// 5.466 (CH): strict two-phase choke flow -- Perkins (1993) and Sachdeva
/// (1986), the two critical-flow models that price the mass flux through the
/// bore from the upstream state AND the downstream pressure, with an implicit
/// critical pressure ratio instead of the "critical flow only" comment the
/// 5.281 Gilbert family carries.
///
/// Perkins, T.K., "Critical and Sub-Critical Flow of Multiphase Mixtures
/// Through Chokes", SPE-20633-PA, SPE Drilling & Completion 8(4):271-276,
/// 1993. Formulas below follow the Al-Safran & Kelkar 2009 (SPE 109243)
/// Appendix A restatement, Eq. A-3 (polytropic n), Eq. A-12 (critical ratio),
/// Eq. A-16 (mass rate, A2 << A1 form).
///
/// Sachdeva, R., Schmidt, Z., Brill, J.P., Blais, R.M., "Two-Phase Flow
/// Through Chokes", SPE 15657-MS, 1986. Formulas follow the SI restatement
/// of Hotvedt/Grimstad/Imsland (arXiv:2103.12513 Eqs.12-17) and the critical
/// ratio of Kenig Buffa & Bali no, JEM2017-0041 Eq.32.
///
/// Both are homogeneous, no-slip, frozen-flow models: x2 = x1, no interphase
/// mass transfer, liquid incompressible, gas polytropic/isentropic.
///
/// The Sachdeva model keeps TWO exponents on purpose: the momentum equation
/// is written p v_g^n = const while the integrated energy equation uses the
/// isentropic p v_g^k = const (R1 conclusion 7; R2 section 3.1 flags this as
/// the original model's internal inconsistency). The implementation keeps
/// k and n both, verbatim -- it does not unify them.
///
/// All pressures ABSOLUTE. A back pressure at or above the upstream pressure
/// passes nothing; negative pressures are refused.
struct StrictChoke
{
    enum class Model { perkins, sachdeva };

    Model model = Model::perkins;
    double area = 0;               // m2; if zero, the bore is taken from diameter
    double diameter = 0;           // m, choke bean bore (alternative to area)
    double dischargeCoeff = 0;     // Cd; 0 => model default (0.826 / 0.85)
    double upstreamPressure = 0;    // p1, Pa abs
    double downstreamPressure = 0; // p2, Pa abs, >= 0
    double upstreamTemperature = 0; // T1, K
    double compressibility = 1.0;  // Z, upstream gas factor
    double gasMolarMass = 0;       // M_G, kg/mol
    double vaporQuality = 0;       // x, upstream gas mass fraction in [0,1]
    double kappa = 0;              // k = cp_g / cv_g, > 1
    double gasSpecificHeat = 0;    // C_vg, gas specific heat
    double liquidSpecificHeat = 0; // C_L, liquid specific heat
    double liquidDensity = 0;      // rho_l, kg/m3
    // Sachdeva three-phase split: eta_G = x, eta_O + eta_W = 1 - x.
    double oilFraction = 0;        // eta_O, oil mass fraction
    double waterFraction = 0;      // eta_W, water mass fraction
    double oilDensity = 0;         // rho_o, kg/m3
    double waterDensity = 0;       // rho_w, kg/m3
};

struct StrictChokeFlow
{
    double massRate = 0;                    // kg/s
    double pressureRatio = 0;               // p2 / p1
    double criticalDownstreamPressure = 0;  // p1 * yc
    double criticalRatio = 0;                // yc, implicit critical pressure ratio
    double polytropicExponent = 0;          // n, Ros 1961 polytropic exponent
    double throatDensity = 0;                // rho2, homogeneous throat density
    bool choked = false;                    // p2/p1 <= yc
    int fixedPointIterations = 0;           // yc fixed-point count actually used
    bool fixedPointConverged = false;       // yc fixed-point met tolerance
};

/// Solve the strict two-phase choke for the chosen model. A non-converged yc
/// fixed point is a loud refusal (iterations reported in the message), never
/// a silent difference or an approximate ratio.
StrictChokeFlow strictChokeSolve(const StrictChoke& v);

/// Parse a model name ("perkins", "sachdeva"). Returns false if unknown.
bool strictChokeParseModel(const std::string& name, StrictChoke::Model& out);

} // namespace cf
