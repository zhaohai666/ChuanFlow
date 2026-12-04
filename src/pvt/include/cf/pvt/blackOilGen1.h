#pragma once

#include <vector>

#include "cf/common/Labels.h"

namespace cf::pvt
{

/// 5.258 (D7): black-oil PVT table generation, family 1 — Beal (1946) dead-oil
/// viscosity, Glaso (1980) solution GOR / bubble point, on top of the existing
/// Vazquez-Beggs (1980) Rs/Bo and Beggs-Robinson (1975) viscosities from
/// BlackOil.h. Native published oilfield units (psia, degF, scf/STB, rb/STB,
/// cp); every row is a closed form a checker re-derives with math.log10 /
/// math.pow at 1e-12.

/// Beal (1946, Trans. AIME 165:94) dead-oil viscosity, cp:
///   muod = (0.32 + 1.8e7/API^4.53) (360/(T+200))^a,  T degF
///   a    = 10^(0.43 + 8.33/API)
double bealDeadOilViscosityCp(double api, double TF);

/// Glaso (1980, JPT 32:785, SPE-8016) saturated solution GOR, scf/STB:
///   Rs = gamma_g [ (API^0.989 / T^0.172) 10^F ]^1.2255,  T degF, p psia
///   F  = 2.8869 - sqrt(14.1811 - 3.3093 log10 p)
/// Requires 14.1811 - 3.3093 log10 p >= 0 (p <= 19282 psia), else fatal.
double glasoRsScfStb(double pPsia, double gasGravity, double api, double TF);

/// Glaso (1980) bubble point, psia:
///   pb* = (Rs/gamma_g)^0.816 T^0.172 API^-0.989,  T degF
///   pb  = 10^(1.7669 + 1.7447 log10 pb* - 0.30218 (log10 pb*)^2)
double glasoBubblePointPsia(double rsScfStb, double gasGravity, double api,
                            double TF);

/// One row of the generated table.
struct BlackOilTable1Row
{
    double pPsia = 0;
    double rsGlaso = 0; // scf/STB (declared bubble GOR above pb)
    double rsVB = 0;    // scf/STB, Vazquez-Beggs at p (below pb only meaningful)
    double boVB = 0;    // rb/STB, Vazquez-Beggs with the Glaso pb
    double muodBeal = 0;  // cp
    double muodBR = 0;    // cp
    double muoBR = 0;     // cp, Beggs-Robinson live oil at rsGlaso
};

/// Generated table plus the Glaso bubble point of the declared bubble GOR.
struct BlackOilTable1
{
    double pbPsia = 0;
    std::vector<BlackOilTable1Row> rows;
};

/// Build the family-1 table over a declared pressure grid. rsBubbleScfStb is
/// the saturated solution GOR at the bubble point (declared input). All
/// correlations are evaluated in their published units; non-positive or
/// out-of-domain inputs are refused loudly.
BlackOilTable1 blackOilTableGen1(double gasGravity, double api, double TF,
                                 double rsBubbleScfStb,
                                 const std::vector<double>& pressuresPsia);

} // namespace cf::pvt
