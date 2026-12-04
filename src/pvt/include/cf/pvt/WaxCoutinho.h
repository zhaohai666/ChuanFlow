#pragma once

#include "cf/common/Labels.h"
#include "cf/pvt/Components.h" // kGasConstant

namespace cf::pvt
{

/// Coutinho-type wax solubility with an activity coefficient: the
/// solid-liquid equilibrium of the van't Hoff / Schroder-van Laar line
/// (see WaxSolubility.h) combined with a regular-solution
/// (Scatchard-Hildebrand) liquid-phase activity coefficient for the
/// precipitating wax component, in the dilute-wax form used by the
/// Coutinho, Stenby & Andersen class of wax models:
///
///   ln gamma_wax(T) = V_wax (delta_wax - delta_oil)^2 / (R T)  >= 0
///   x_sat(T)        = exp[-(dHf / R) (1/T - 1/Tf)] / gamma_wax
///
/// The dilute-wax simplification phi_oil ~ 1 (the wax is dilute in its
/// own oil)
/// collapses the Flory-Huggins size term of the full regular-solution
/// expression, leaving only the enthalpic Scatchard-Hildebrand term; the
/// activity coefficient of the pure solid is unity, as in the ideal line.
/// Because gamma_wax >= 1, the equilibrium solubility sits AT OR BELOW the
/// ideal value: a wax whose solubility parameter mismatches the oil's
/// precipitates earlier (larger deposit at the same T). delta_wax ==
/// delta_oil gives gamma_wax = 1 exactly and reproduces the ideal
/// van't Hoff value bit for bit.
///
/// UNITS (all SI, no hidden conversions inside):
///   delta_*  Pa^0.5. The literature quotes Hildebrand parameters in
///            MPa^0.5; 1 MPa^0.5 = 1e3 Pa^0.5, so 16.3 MPa^0.5 enters as
///            1.63e4 Pa^0.5.
///   vWax     m3/mol (460 cm3/mol enters as 4.60e-4 m3/mol).
///   T, Tf    K; dHf J/mol; R = kGasConstant.
///
/// Reference magnitudes for the n-tetracosane (n-C24H50) wax probe of the
/// verification case - typical literature order of magnitude, the case
/// declaration is authoritative, the kernel carries no built-in table:
///   delta_wax ~ 16.30 MPa^0.5 = 1.63e4 Pa^0.5 (n-C24H50 liquid, Hansen /
///            Barton handbook compilation; n-alkane liquids span
///            15.5-16.5 MPa^0.5)
///   delta_oil ~ 15.5 MPa^0.5 = 1.55e4 Pa^0.5 (live/dead oil as a liquid
///            n-alkane mixture, same compilations)
///   vWax      ~ 460 cm3/mol = 4.60e-4 m3/mol (n-C24H50 liquid molar
///            volume near its melting point)
///
/// The function is a pure, stateless transcription of the closed form; it
/// is deliberately independent of the PR flash so a checker can reproduce
/// it with nothing but math.exp and the five declared constants.
///
/// @param T        absolute temperature, K (must be > 0)
/// @param Tf       pure-wax melting temperature, K (must be > 0)
/// @param dHf      molar fusion enthalpy, J/mol
/// @param deltaWax wax Hildebrand solubility parameter, Pa^0.5 (>= 0)
/// @param deltaOil oil Hildebrand solubility parameter, Pa^0.5 (>= 0)
/// @param vWax     wax liquid molar volume, m3/mol (must be > 0)
/// @return         equilibrium liquid mole fraction of the wax component,
///                 in (0, inf); clamp to 1 for a miscibility
///                 interpretation. Never above the ideal value.
scalar coutinhoWaxSaturationMoleFraction(scalar T, scalar Tf, scalar dHf,
                                         scalar deltaWax, scalar deltaOil,
                                         scalar vWax);

} // namespace cf::pvt
