#include "cf/1d/FiredHeater.h"

#include <cmath>
#include <string>

#include "cf/common/Error.h"
#include "cf/pvt/BlackOil.h"

namespace cf
{

namespace
{

// NIST Chemistry WebBook (Chase, 1998, NIST-JANAF Thermochemical Tables,
// 4th ed.) Shomate coefficients: Cp = A + B t + C t^2 + D t^3 + E/t^2 J/mol/K,
// H(T)-H(298.15) = A t + B t^2/2 + C t^3/3 + D t^4/4 - E/t + F - H kJ/mol,
// with t = T/1000. Ranges below are the NIST table ranges; the H2O first
// row (NIST 500-1700 K) extrapolates to 298 K within 0.001 kJ/mol.
struct ShomateRow
{
    double tMin;
    double tMax;
    double A;
    double B;
    double C;
    double D;
    double E;
    double F;
    double G;
    double H;
};

const ShomateRow kCO2[] = {
    {298.0, 1200.0, 24.99735, 55.18696, -33.69137, 7.948387, -0.136638,
     -403.6075, 228.2431, -393.5224},
    {1200.0, 6000.0, 58.16639, 2.720074, -0.492289, 0.038844, -6.447293,
     -425.9186, 263.6125, -393.5224},
};

const ShomateRow kH2O[] = {
    {298.0, 1700.0, 30.09200, 6.832514, 6.793435, -2.534480, 0.082139,
     -250.8810, 223.3967, -241.8264},
    {1700.0, 6000.0, 41.96426, 8.622053, -1.499780, 0.098119, -11.15764,
     -272.1797, 219.7809, -241.8264},
};

const ShomateRow kO2[] = {
    {298.0, 700.0, 31.32234, -20.23531, 57.86644, -36.50624, -0.007374,
     -8.903471, 246.7945, 0.0},
    {700.0, 2000.0, 30.03235, 8.772972, -3.988133, 0.788313, -0.741599,
     -11.32468, 236.1663, 0.0},
    {2000.0, 6000.0, 20.91111, 10.72071, -2.020498, 0.146449, 9.245722,
     5.337651, 237.6185, 0.0},
};

const ShomateRow kN2[] = {
    {298.0, 500.0, 28.98641, 1.853978, -9.647459, 16.63537, 0.000117,
     -8.671914, 226.4168, 0.0},
    {500.0, 2000.0, 19.50583, 19.88705, -8.598535, 1.369784, 0.527601,
     -4.935202, 212.3900, 0.0},
    {2000.0, 6000.0, 35.51872, 1.128728, -0.196103, 0.014662, -4.553760,
     -18.97091, 224.9810, 0.0},
};

const ShomateRow kSO2[] = {
    {298.0, 1200.0, 21.43049, 74.35094, -57.75217, 16.35534, 0.086731,
     -305.7688, 254.8872, -296.8422},
    {1200.0, 6000.0, 57.48188, 1.009328, -0.076290, 0.005174, -4.045401,
     -324.4140, 302.7798, -296.8422},
};

const ShomateRow* kRows[] = {kCO2, kH2O, kO2, kN2, kSO2};
const int kRowCount[] = {2, 2, 3, 3, 2};

// Species indices: CO2, H2O, O2, N2, SO2.
enum Species
{
    SpCO2 = 0,
    SpH2O = 1,
    SpO2 = 2,
    SpN2 = 3,
    SpSO2 = 4,
    SpCount = 5
};

double shomateRawH(Species sp, double T)
{
    const ShomateRow* rows = kRows[sp];
    const int n = kRowCount[sp];
    int i = 0;
    while (i + 1 < n && T > rows[i].tMax) ++i;
    const ShomateRow& r = rows[i];
    const double t = T / 1000.0;
    const double t2 = t * t;
    return r.A * t + r.B * t2 / 2.0 + r.C * t2 * t / 3.0
         + r.D * t2 * t2 / 4.0 - r.E / t + r.F - r.H;
}

// H(T) - H(298.15) in kJ/mol.
double sensibleH(Species sp, double T)
{
    return shomateRawH(sp, T) - shomateRawH(sp, 298.15);
}

// Wet-flue-gas sensible enthalpy per kg fuel, kJ/kg fuel. n in kmol/kg.
double mixtureSensible(const double n[SpCount], double T)
{
    double e = 0.0;
    for (int i = 0; i < SpCount; ++i)
        e += n[i] * 1000.0 * sensibleH(static_cast<Species>(i), T);
    return e;
}

} // namespace

FiredHeaterSolution firedHeaterSolve(const FiredHeater& c)
{
    const double frac[5] = {c.carbon, c.hydrogen, c.sulfur, c.oxygen,
                            c.nitrogen};
    const char* names[5] = {"carbon", "hydrogen", "sulfur", "oxygen",
                            "nitrogen"};
    for (int i = 0; i < 5; ++i)
    {
        if (!(frac[i] >= 0.0) || !std::isfinite(frac[i]))
            cfFatal(std::string("firedHeater: fuel ") + names[i]
                    + " mass fraction must be non-negative and finite");
    }
    const double fracSum = c.carbon + c.hydrogen + c.sulfur + c.oxygen
                         + c.nitrogen;
    if (std::abs(fracSum - 1.0) > 1e-6)
        cfFatal("firedHeater: fuel ultimate analysis fractions (carbon, "
                "hydrogen, sulfur, oxygen, nitrogen) must sum to 1");
    if (!(c.lhv > 0.0))
        cfFatal("firedHeater: lhv must be positive");
    if (!(c.excessAir >= 0.0))
        cfFatal("firedHeater: excessAir must be non-negative");
    if (!(c.fuelRate > 0.0))
        cfFatal("firedHeater: fuelRate must be positive");
    if (!(c.airTemperature >= 298.15))
        cfFatal("firedHeater: airTemperature must be at least 298.15 K");
    if (!(c.stackTemperature > 298.15))
        cfFatal("firedHeater: stackTemperature must be above 298.15 K");
    if (!(c.stackTemperature > c.airTemperature))
        cfFatal("firedHeater: stackTemperature must exceed airTemperature");
    if (!(c.radiationLoss >= 0.0) || !(c.radiationLoss < 1.0))
        cfFatal("firedHeater: radiationLoss must lie in [0, 1)");
    if (!(c.tubeOuterDiameter > 0.0))
        cfFatal("firedHeater: tubeOuterDiameter must be positive");
    if (!(c.tubeInnerDiameter > 0.0))
        cfFatal("firedHeater: tubeInnerDiameter must be positive");
    if (!(c.tubeInnerDiameter < c.tubeOuterDiameter))
        cfFatal("firedHeater: tubeInnerDiameter must sit strictly below "
                "tubeOuterDiameter");
    if (!(c.tubeLength > 0.0))
        cfFatal("firedHeater: tubeLength must be positive");
    if (!(c.tubeCount >= 1.0) || std::floor(c.tubeCount) != c.tubeCount)
        cfFatal("firedHeater: tubeCount must be a whole number >= 1");
    if (!(c.wallConductivity > 0.0))
        cfFatal("firedHeater: wallConductivity must be positive");
    if (!(c.tubeRoughness >= 0.0))
        cfFatal("firedHeater: tubeRoughness must be non-negative");
    if (!(c.processMassRate > 0.0))
        cfFatal("firedHeater: processMassRate must be positive");
    if (!(c.processDensity > 0.0))
        cfFatal("firedHeater: processDensity must be positive");
    if (!(c.processCp > 0.0))
        cfFatal("firedHeater: processCp must be positive");
    if (!(c.processViscosity > 0.0))
        cfFatal("firedHeater: processViscosity must be positive");
    if (!(c.processConductivity > 0.0))
        cfFatal("firedHeater: processConductivity must be positive");
    if (!(c.processBulkTemperature > 0.0))
        cfFatal("firedHeater: processBulkTemperature must be positive");

    FiredHeaterSolution s;

    // ---- combustion stoichiometry (per kg fuel) ----
    const double nC = c.carbon / 12.0;     // kmol C/kg
    const double nH = c.hydrogen / 1.0;    // kmol H/kg
    const double nS = c.sulfur / 32.0;     // kmol S/kg
    const double nO = c.oxygen / 16.0;     // kmol O/kg
    const double nN = c.nitrogen / 28.0;   // kmol N2/kg
    const double o2Stoich = nC + nH / 4.0 + nS - nO / 2.0;
    if (!(o2Stoich > 0.0))
        cfFatal("firedHeater: fuel ultimate analysis has no combustible "
                "matter (stoichiometric oxygen demand is non-positive)");
    const double o2Actual = o2Stoich * (1.0 + c.excessAir);
    const double airMass = o2Actual * 32.0 / 0.232;
    const double nN2Air = airMass * 0.768 / 28.0;

    s.stoichiometricO2 = o2Stoich;
    s.excessO2 = c.excessAir * o2Stoich;
    s.stoichiometricAir = o2Stoich * 32.0 / 0.232;
    s.actualAir = airMass;
    s.co2 = nC;
    s.h2o = nH / 2.0;
    s.so2 = nS;
    s.o2 = c.excessAir * o2Stoich;
    s.n2 = nN2Air + nN;
    s.wetFlueGas = s.co2 + s.h2o + s.so2 + s.o2 + s.n2;
    s.dryFlueGas = s.wetFlueGas - s.h2o;
    s.yCO2Dry = s.co2 / s.dryFlueGas;
    s.yO2Dry = s.o2 / s.dryFlueGas;
    s.ySO2Dry = s.so2 / s.dryFlueGas;

    // ---- air / stack enthalpy and efficiency ----
    double airSpecies[SpCount] = {0.0, 0.0, o2Actual, nN2Air, 0.0};
    double prodSpecies[SpCount] = {s.co2, s.h2o, s.o2, s.n2, s.so2};
    s.airTemperature = c.airTemperature;
    s.stackTemperature = c.stackTemperature;
    s.airSensible = mixtureSensible(airSpecies, c.airTemperature);
    s.stackSensible = mixtureSensible(prodSpecies, c.stackTemperature);
    s.airCredit = s.airSensible / c.lhv;
    s.stackLoss = s.stackSensible / c.lhv;
    s.radiationLossFraction = c.radiationLoss;
    const double qAbsPerKg = c.lhv + s.airSensible - s.stackSensible
                           - c.radiationLoss * c.lhv;
    if (!(qAbsPerKg > 0.0))
        cfFatal("firedHeater: absorbed duty must be positive (stack and "
                "radiation losses exceed the fuel heat release)");
    s.efficiency = qAbsPerKg / c.lhv;
    s.heatInput = c.fuelRate * c.lhv * 1000.0;     // W
    s.heatAbsorbed = c.fuelRate * qAbsPerKg * 1000.0; // W

    // ---- adiabatic flame temperature (no dissociation) ----
    const double target = c.lhv + s.airSensible;
    const auto productEnthalpy = [&](double T)
    {
        return mixtureSensible(prodSpecies, T) - target;
    };
    double lo = 298.15;
    double hi = 6000.0;
    if (productEnthalpy(hi) < 0.0)
        cfFatal("firedHeater: adiabatic flame temperature exceeds the "
                "6000 K Shomate envelope");
    for (int it = 0; it < 200; ++it)
    {
        const double mid = 0.5 * (lo + hi);
        if (mid == lo || mid == hi) break;
        if (productEnthalpy(mid) < 0.0) lo = mid;
        else hi = mid;
    }
    s.adiabaticFlameTemperature = 0.5 * (lo + hi);
    if (!(c.stackTemperature < s.adiabaticFlameTemperature))
        cfFatal("firedHeater: stackTemperature must sit below the adiabatic "
                "flame temperature");

    // ---- tube side inside film and wall temperatures ----
    const double do_ = c.tubeOuterDiameter;
    const double di = c.tubeInnerDiameter;
    const int Nt = static_cast<int>(c.tubeCount);
    s.area = Nt * M_PI * do_ * c.tubeLength;
    s.flowArea = Nt * 0.25 * M_PI * di * di;
    s.massFlux = c.processMassRate / s.flowArea;
    s.velocity = s.massFlux / c.processDensity;
    s.reynolds = s.massFlux * di / c.processViscosity;
    s.prandtl = c.processCp * c.processViscosity / c.processConductivity;
    s.friction = pvt::colebrookDarcyFriction(s.reynolds,
                                             c.tubeRoughness / di);
    if (s.reynolds <= 2300.0)
    {
        s.nusselt = 3.66;
    }
    else
    {
        const double f8 = s.friction / 8.0;
        s.nusselt = f8 * (s.reynolds - 1000.0) * s.prandtl
                  / (1.0 + 12.7 * std::sqrt(f8)
                               * (std::pow(s.prandtl, 2.0 / 3.0) - 1.0));
    }
    s.insideH = s.nusselt * c.processConductivity / di;
    s.heatFlux = s.heatAbsorbed / s.area;
    s.filmDrop = s.heatFlux * do_ / (di * s.insideH);
    s.wallDrop = s.heatFlux * do_ * std::log(do_ / di)
               / (2.0 * c.wallConductivity);
    s.wallInnerTemperature = c.processBulkTemperature + s.filmDrop;
    s.wallOuterTemperature = s.wallInnerTemperature + s.wallDrop;
    return s;
}

} // namespace cf
